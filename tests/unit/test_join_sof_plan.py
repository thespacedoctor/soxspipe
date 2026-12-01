"""The data organiser pairs UV-VIS and NIR merged spectra by their `(OBS ID, TPL START)` set (DY-2370).

A pair is joined only when both arms hold the same set and the same mode. Every other spectrum gets a single-arm SOF.
"""

from __future__ import annotations

import pytest

from soxspipe.commonutils.join_sofs import plan_join_sofs, science_arm

pytestmark = pytest.mark.unit

TPL_A = "2024-01-02T03:00:00"
TPL_B = "2024-01-02T05:00:00"


def _arm(
    arm: str,
    runs=((101, TPL_A),),
    *,
    sof=None,
    mode="STARE",
    firstFrame=None,
    objectName="SN2024abc",
    filepath=None,
    **overrides,
) -> science_arm:
    """Return the merged spectrum of one arm of one science SOF."""
    return science_arm(
        sof=sof or f"{arm}-{mode}-{sorted(runs)[0][1]}.sof",
        arm=arm,
        mode=mode,
        tag=f"SCI_SLIT_FLUX_{arm}",
        filepath=filepath or f"./reduced/2024-01-01/soxs-{mode.lower()}/{sof or arm}.fits",
        objectName=objectName,
        firstFrame=firstFrame or ("20240102T030500" if arm == "VIS" else "20240102T030511"),
        templateRuns=frozenset((str(obsId), start) for obsId, start in runs),
        **overrides,
    )


def test_a_uv_vis_and_a_nir_arm_with_the_same_template_runs_make_one_joined_plan() -> None:
    # ARRANGE
    arms = [_arm("NIR"), _arm("VIS")]

    # ACT
    plans, warnings = plan_join_sofs(arms)

    # ASSERT
    assert [[a.arm for a in plan.arms] for plan in plans] == [["VIS", "NIR"]]
    assert plans[0].mode == "STARE"
    assert warnings == []


def _shape(plans) -> list[tuple[str, ...]]:
    """Return the arms of each plan, for comparing plans."""
    return sorted(tuple(a.arm for a in plan.arms) for plan in plans)


def test_a_joined_plan_is_named_from_the_first_frame_of_either_arm_the_arm_field_and_the_mode() -> None:
    # ARRANGE
    arms = [_arm("VIS", firstFrame="20240102T030511"), _arm("NIR", firstFrame="20240102T030500")]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert plans[0].sof == "20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"


def test_a_lone_arm_makes_a_single_arm_plan_named_for_its_arm_without_a_warning() -> None:
    # ARRANGE
    arms = [_arm("VIS")]

    # ACT
    plans, warnings = plan_join_sofs(arms)

    # ASSERT
    assert [plan.sof for plan in plans] == ["20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"]
    assert _shape(plans) == [("VIS",)]
    assert warnings == []


def test_arms_with_different_template_starts_are_not_joined_and_need_no_warning() -> None:
    # ARRANGE
    arms = [_arm("VIS", ((101, TPL_A),)), _arm("NIR", ((101, TPL_B),))]

    # ACT
    plans, warnings = plan_join_sofs(arms)

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",)]
    assert warnings == []


def test_the_same_template_start_under_two_observation_ids_is_not_joined() -> None:
    # ARRANGE
    arms = [_arm("VIS", ((101, TPL_A),)), _arm("NIR", ((202, TPL_A),))]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",)]


def test_a_partial_overlap_leaves_both_arms_single_and_warns_naming_both_sofs() -> None:
    # ARRANGE
    vis = _arm("VIS", ((101, TPL_A), (101, TPL_B)), sof="vis-two-runs.sof")
    nir = _arm("NIR", ((101, TPL_A),), sof="nir-one-run.sof")

    # ACT
    plans, warnings = plan_join_sofs([vis, nir])

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",)]
    assert len(warnings) == 2
    assert all("vis-two-runs.sof" in w and "nir-one-run.sof" in w for w in warnings)


def test_two_spectra_of_one_arm_with_the_same_runs_are_not_joined_to_the_other_arm() -> None:
    # ARRANGE
    arms = [_arm("VIS", sof="vis-a.sof"), _arm("VIS", sof="vis-b.sof"), _arm("NIR", sof="nir.sof")]

    # ACT
    plans, warnings = plan_join_sofs(arms)

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",), ("VIS",)]
    assert warnings


def test_arms_of_different_modes_with_the_same_runs_are_not_joined() -> None:
    # ARRANGE
    arms = [_arm("VIS", mode="NOD"), _arm("NIR", mode="STARE")]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",)]


def test_a_nod_pair_is_joined_with_mode_nod() -> None:
    # ARRANGE
    arms = [_arm("VIS", mode="NOD"), _arm("NIR", mode="NOD")]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert [plan.mode for plan in plans] == ["NOD"]
    assert "_JOIN_NOD_" in plans[0].sof


@pytest.mark.parametrize("unusable", [{"unusableFrames": 2}, {"runs": ()}])
def test_an_arm_with_a_frame_that_has_no_template_start_is_single_and_reported(unusable) -> None:
    # ARRANGE
    unusableFrames = unusable.get("unusableFrames", 0)
    vis = _arm("VIS", unusable.get("runs", ((101, TPL_A),)), sof="vis.sof", unusableFrames=unusableFrames)
    nir = _arm("NIR", sof="nir.sof")

    # ACT
    plans, warnings = plan_join_sofs([vis, nir])

    # ASSERT
    assert _shape(plans) == [("NIR",), ("VIS",)]
    assert any("vis.sof" in w and "eso tpl start" in w for w in warnings)


def test_an_object_name_becomes_a_safe_token_in_the_sof_name() -> None:
    # ARRANGE
    arms = [_arm("VIS", objectName="SN 2024-abc/1")]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert plans[0].sof == "20240102T030500_VIS_JOIN_STARE_SN_2024_ABC_1.sof"


def _colliding_arms() -> list[science_arm]:
    """Two UV-VIS spectra of one object that start at the same second, so their plans share a stem."""
    return [_arm("VIS", ((1, TPL_A),), sof="vis-a.sof"), _arm("VIS", ((2, TPL_A),), sof="vis-b.sof")]


def test_two_plans_that_share_a_stem_get_different_names_whatever_the_order_of_the_arms() -> None:
    # ARRANGE
    arms = _colliding_arms()

    # ACT
    forward, _ = plan_join_sofs(arms)
    backward, _ = plan_join_sofs(arms[::-1])

    # ASSERT
    names = {plan.arms[0].sof: plan.sof for plan in forward}
    assert len(set(names.values())) == 2
    assert names == {plan.arms[0].sof: plan.sof for plan in backward}
    assert all(name.startswith("20240102T030500_VIS_JOIN_STARE_SN2024ABC_") for name in names.values())


def test_a_plan_keeps_the_name_its_arms_already_had() -> None:
    # ARRANGE
    arms = [_arm("VIS")]
    existing = {frozenset(arm.filepath for arm in arms): "renamed-earlier.sof"}

    # ACT
    plans, _ = plan_join_sofs(arms, existingNames=existing)

    # ASSERT
    assert [plan.sof for plan in plans] == ["renamed-earlier.sof"]


def test_an_added_observation_does_not_rename_the_sofs_that_exist() -> None:
    # ARRANGE
    first = _arm("VIS", ((1, TPL_A),), sof="vis-a.sof")
    firstPlans, _ = plan_join_sofs([first])
    existing = {frozenset(arm.filepath for arm in plan.arms): plan.sof for plan in firstPlans}
    added = _arm("VIS", ((2, TPL_A),), sof="vis-b.sof", filepath="./reduced/other/b.fits")

    # ACT
    plans, _ = plan_join_sofs([added, first], existingNames=existing)

    # ASSERT
    names = {plan.arms[0].sof: plan.sof for plan in plans}
    assert names["vis-a.sof"] == firstPlans[0].sof == "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"
    assert names["vis-b.sof"] != names["vis-a.sof"]


def test_a_name_that_an_earlier_set_of_arms_used_is_not_reused_for_other_arms() -> None:
    # ARRANGE
    old = _arm("VIS", sof="vis-old.sof", filepath="./reduced/old.fits")
    new = _arm("VIS", sof="vis-new.sof", filepath="./reduced/new.fits")
    existing = {frozenset([old.filepath]): "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"}

    # ACT
    plans, _ = plan_join_sofs([new], existingNames=existing)

    # ASSERT
    assert plans[0].sof != "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"


def test_an_object_with_no_usable_characters_is_named_unknown_in_the_sof_name() -> None:
    # ARRANGE
    arms = [_arm("VIS", objectName="--")]

    # ACT
    plans, _ = plan_join_sofs(arms)

    # ASSERT
    assert plans[0].sof == "20240102T030500_VIS_JOIN_STARE_UNKNOWN.sof"


def test_a_reserved_name_is_not_taken_by_a_new_plan() -> None:
    # ARRANGE
    arms = [_arm("VIS")]

    # ACT
    plans, _ = plan_join_sofs(arms, reservedNames=frozenset({"20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"}))

    # ASSERT
    assert plans[0].sof != "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"
    assert plans[0].sof.startswith("20240102T030500_VIS_JOIN_STARE_SN2024ABC_")
