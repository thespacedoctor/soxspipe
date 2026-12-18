"""The X-Shooter default settings hold every SOXS key, and the two files fail a test when they drift (DY-2668)."""

from __future__ import annotations

import fnmatch
from collections.abc import Mapping
from typing import Any

import pytest

from tests.factories.shipped_settings import flatten, shipped_settings

pytestmark = pytest.mark.unit

ARMS = ("uvb", "vis", "nir")
# X-SHOOTER HAS THREE ARMS, SO A KEY THAT SOXS HOLDS FOR ANY ARM NEEDS AN ENTRY FOR EACH OF THEM
XSH_ARMS = frozenset(ARMS)
# DECISION 16 OF DY-2664: THE X-SHOOTER QC RANGES COME FROM ITS OWN REDUCTIONS IN A LATER WAVE (DY-2678), SO THIS
# TEST LEAVES `qc-acceptable-ranges` OUT OF BOTH FILES
SKIPPED_SECTION = "qc-acceptable-ranges"
# KEYS ONE FILE HOLDS AND THE OTHER NEED NOT. A PATTERN MATCHES THE DOTTED KEY WITH THE ARM LEFT OUT
SOXS_ONLY_ALLOWED = {
    "nir-max-detector-temp-k": "THE DATA ORGANISER READS IT FOR SOXS ONLY (`ESO INS TEMP217 VAL`)",
    "soxs-spat-solution.wavelength-ramps.*": "THE RAMPS ARE FITTED TO THE RED ENDS OF SOXS NIR ORDERS 13 AND 14",
    "soxs-*.apply-telluric-shift": (
        "THE TELLURIC CORRECTION NEEDS THE TELLURIC LINE LIST, WHICH SHIPS FOR SOXS ONLY, AND ITS 5 ARCSEC SLIT "
        "RULE IS FOR THE SOXS NIR ARM (DY-2462)"
    ),
}
# KEYS THAT X-SHOOTER NEEDS FOR SOME ARMS ONLY: A PATTERN MATCHES THE DOTTED KEY WITH THE ARM LEFT OUT, AND NAMES THE
# ARMS THE X-SHOOTER DEFAULTS LEAVE OUT
SOXS_ARMS_NOT_NEEDED = {
    "soxs-*.sky-tuning.*": (
        frozenset({"uvb", "vis"}),
        "THE BLOCK DRIVES THE GLOBAL SKY-LINE FIT, WHICH horne_extraction.py READS FOR THE NIR ARM ONLY (DY-2682). "
        "X-SHOOTER VIS TUNES EACH ORDER ALONE AND READS NO SETTING OF THE BLOCK, AS SOXS VIS DOES (DY-2730)",
    ),
}
# EACH STANDARD OR OFFSET SECTION COPIES AN X-SHOOTER SCIENCE SECTION, WITH THE ARMS AND KEYS THAT SOXS GIVES THE RECIPE
# (tests/unit/test_xsh_std_offset_settings.py CHECKS THEM EXACTLY). A KEY THAT SOXS SETS FOR ONE ARM ONLY IS THEREFORE
# NOT NEEDED FOR THE OTHER ARMS HERE, WHICH THE ARM CHECK BELOW WOULD DEMAND
COPIED_SECTIONS = {
    "soxs-stare-std": "soxs-stare",
    "soxs-nod-std": "soxs-nod",
    "soxs-offset": "soxs-nod",
}
XSH_ONLY_ALLOWED = {
    "soxs-mflat.scale-d2-to-qth": "THE UVB D2 LAMP FLAT IS SCALED TO THE QTH FLAT, WHICH SOXS HAS NO D2 LAMP FOR",
}


def keys_by_arm(settings: Mapping[str, Any]) -> dict[str, frozenset[str]]:
    """Return the arms each key is set for, keyed by the dotted key with the arm left out.

    Only the arm directly below a recipe section is an arm: a key such as `soxs-response.uvb` is the section's arm
    block, while an arm name deeper in the tree is a plain key. A key with no arm block has an empty arm set.
    """
    arms: dict[str, set[str]] = {}
    for path in flatten(settings):
        if SKIPPED_SECTION in path:
            continue
        isArmBlock = len(path) > 2 and path[1] in XSH_ARMS
        armFree = path[:1] + path[2:] if isArmBlock else path
        arms.setdefault(".".join(armFree), set())
        if isArmBlock:
            arms[".".join(armFree)].add(path[1])
    return {key: frozenset(value) for key, value in arms.items()}


def is_allowed(key: str, allowed: Mapping[str, str]) -> bool:
    """Return whether the dotted key, with its arm left out, matches a pattern of the allow-list."""
    return any(fnmatch.fnmatchcase(key, pattern) for pattern in allowed)


def needed_xsh_arms(key: str) -> frozenset[str]:
    """Return the arms the X-Shooter defaults must set a per-arm SOXS key for, less `SOXS_ARMS_NOT_NEEDED`."""
    for pattern, (arms, _) in SOXS_ARMS_NOT_NEEDED.items():
        if fnmatch.fnmatchcase(key, pattern):
            return XSH_ARMS - arms
    return XSH_ARMS


def drift(soxs: Mapping[str, Any], xsh: Mapping[str, Any]) -> list[str]:
    """Return one line for each way the X-Shooter defaults fall short of, or go beyond, the SOXS defaults."""
    soxsKeys, xshKeys = keys_by_arm(soxs), keys_by_arm(xsh)
    problems = []
    for key, arms in sorted(soxsKeys.items()):
        if is_allowed(key, SOXS_ONLY_ALLOWED):
            continue
        if key not in xshKeys:
            problems.append(f"{key}: in the SOXS defaults, not in the X-Shooter defaults")
        elif arms and xshKeys[key] != (needed := needed_xsh_arms(key)) and key.split(".")[0] not in COPIED_SECTIONS:
            missing = sorted(needed - xshKeys[key])
            if missing:
                problems.append(f"{key}: the X-Shooter defaults lack the arms {missing}")
            else:
                extra = sorted(xshKeys[key] - needed)
                problems.append(f"{key}: the X-Shooter defaults set the arms {extra}, which need none")
        elif not arms and xshKeys[key]:
            problems.append(f"{key}: SOXS sets it for no arm, X-Shooter sets it for {sorted(xshKeys[key])}")
    for key in sorted(xshKeys):
        if key not in soxsKeys and not is_allowed(key, XSH_ONLY_ALLOWED):
            problems.append(f"{key}: in the X-Shooter defaults, not in the SOXS defaults")
    return problems


def test_the_packaged_defaults_of_the_two_instruments_hold_the_same_keys() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == []


@pytest.mark.parametrize(
    ("fileName", "allowed"),
    [
        ("soxs_default_settings.yaml", SOXS_ONLY_ALLOWED),
        ("xsh_default_settings.yaml", XSH_ONLY_ALLOWED),
    ],
)
def test_every_allow_list_pattern_still_matches_a_key_of_its_file(fileName: str, allowed: Mapping[str, str]) -> None:
    # ARRANGE
    keys = keys_by_arm(shipped_settings(fileName))

    # ACT
    stale = [pattern for pattern in allowed if not any(fnmatch.fnmatchcase(key, pattern) for key in keys)]

    # ASSERT
    assert stale == []


def test_every_arm_pattern_still_matches_a_key_of_the_soxs_file() -> None:
    # ARRANGE
    keys = keys_by_arm(shipped_settings("soxs_default_settings.yaml"))

    # ACT
    stale = [pattern for pattern in SOXS_ARMS_NOT_NEEDED if not any(fnmatch.fnmatchcase(key, pattern) for key in keys)]

    # ASSERT
    assert stale == []


def test_a_nir_sky_tuning_key_the_xsh_defaults_lack_is_reported() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    del xsh["soxs-stare"]["nir"]["sky-tuning"]["velocity-deg"]

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == ["soxs-stare.sky-tuning.velocity-deg: in the SOXS defaults, not in the X-Shooter defaults"]


def test_a_vis_sky_tuning_block_in_the_xsh_defaults_is_reported() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    xsh["soxs-nod"]["vis"]["sky-tuning"] = {"global-fit": True}

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == ["soxs-nod.sky-tuning.global-fit: the X-Shooter defaults set the arms ['vis'], which need none"]


def test_a_key_added_to_the_soxs_defaults_only_is_reported() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    soxs["soxs-stare"]["vis"]["sky-subtraction"]["a_new_key"] = 1

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == ["soxs-stare.sky-subtraction.a_new_key: in the SOXS defaults, not in the X-Shooter defaults"]


def test_a_key_added_to_the_xsh_defaults_only_is_reported() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    xsh["soxs-join"]["a_new_key"] = 1

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == ["soxs-join.a_new_key: in the X-Shooter defaults, not in the SOXS defaults"]


@pytest.mark.parametrize("arm", ARMS)
def test_a_per_arm_key_that_one_xsh_arm_lacks_is_reported(arm: str) -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    del xsh["soxs-stare"][arm]["lacosmic-sigma"]

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == [f"soxs-stare.lacosmic-sigma: the X-Shooter defaults lack the arms ['{arm}']"]


def test_the_qc_ranges_are_left_out_of_the_comparison() -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")
    soxs["soxs-mbias"]["qc-acceptable-ranges"]["a_new_range"] = [0, 1]

    # ACT
    problems = drift(soxs, xsh)

    # ASSERT
    assert problems == []
