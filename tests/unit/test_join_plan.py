"""The join plan says which products one observation gives, from the arms that did not fail (DY-2368).

A failed or missing arm is *None*. A calibrated arm next to an uncalibrated one is joined with nothing: the
uncalibrated arm is treated as failed, so the joined file never mixes units.
"""

from __future__ import annotations

import pytest

from soxspipe.commonutils.join_spectra import (
    JOINED,
    NO_PRODUCT,
    SINGLE_ARM,
    arm_spectrum,
    plan_join,
)
from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, calibrated_arm_spectrum

pytestmark = pytest.mark.unit


def _arm(arm: str, fluxCal: str) -> arm_spectrum:
    step = VIS_STEP_KMS if arm == "VIS" else NIR_STEP_KMS
    return arm_spectrum(calibrated_arm_spectrum(800.0, 801.0, step), arm, step, 900.0, fluxCal)


def test_two_absolute_arms_give_one_joined_product() -> None:
    # ARRANGE
    vis, nir = _arm("VIS", FLUXCAL_ABSOLUTE), _arm("NIR", FLUXCAL_ABSOLUTE)

    # ACT
    plan = plan_join(vis, nir)

    # ASSERT
    assert plan.kind == JOINED
    assert plan.arms == ("VIS", "NIR")
    assert plan.warnings == ()


@pytest.mark.parametrize(
    ("visFluxCal", "nirFluxCal", "keptArm"),
    [
        (FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED, "VIS"),
        (FLUXCAL_UNCALIBRATED, FLUXCAL_ABSOLUTE, "NIR"),
    ],
)
def test_an_uncalibrated_arm_next_to_an_absolute_arm_is_treated_as_failed(
    visFluxCal: str, nirFluxCal: str, keptArm: str
) -> None:
    # ARRANGE
    vis, nir = _arm("VIS", visFluxCal), _arm("NIR", nirFluxCal)

    # ACT
    plan = plan_join(vis, nir)

    # ASSERT
    droppedArm = "NIR" if keptArm == "VIS" else "VIS"
    assert plan.kind == SINGLE_ARM
    assert plan.arms == (keptArm,)
    assert len(plan.warnings) == 1
    assert droppedArm in plan.warnings[0]
    assert "UNCALIBRATED" in plan.warnings[0]


def test_two_uncalibrated_arms_give_a_single_arm_product_each_and_no_join() -> None:
    # ARRANGE
    vis, nir = _arm("VIS", FLUXCAL_UNCALIBRATED), _arm("NIR", FLUXCAL_UNCALIBRATED)

    # ACT
    plan = plan_join(vis, nir)

    # ASSERT
    assert plan.kind == SINGLE_ARM
    assert plan.arms == ("VIS", "NIR")


@pytest.mark.parametrize("fluxCal", [FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED])
def test_a_failed_nir_arm_leaves_the_vis_arm_as_a_single_arm_product(fluxCal: str) -> None:
    # ARRANGE / ACT
    plan = plan_join(_arm("VIS", fluxCal), None)

    # ASSERT
    assert plan.kind == SINGLE_ARM
    assert plan.arms == ("VIS",)
    assert plan.warnings == ()


@pytest.mark.parametrize("fluxCal", [FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED])
def test_a_failed_vis_arm_leaves_the_nir_arm_as_a_single_arm_product(fluxCal: str) -> None:
    # ARRANGE / ACT
    plan = plan_join(None, _arm("NIR", fluxCal))

    # ASSERT
    assert plan.kind == SINGLE_ARM
    assert plan.arms == ("NIR",)


def test_no_good_arm_gives_no_product() -> None:
    # ARRANGE / ACT
    plan = plan_join(None, None)

    # ASSERT
    assert plan.kind == NO_PRODUCT
    assert plan.arms == ()
