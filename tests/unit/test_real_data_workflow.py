"""Contracts for the real-data acceptance workflow triggers."""

from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.unit

WORKFLOW_PATH = Path(__file__).parents[2] / ".github" / "workflows" / "real-data-tests.yml"


def load_workflow() -> dict:
    """Load the workflow with every scalar kept as a string, so `on` stays a key."""
    # BASELOADER BUILDS ONLY str/list/dict; safe_load WOULD TURN THE `on` KEY INTO True
    return yaml.load(WORKFLOW_PATH.read_text(), Loader=yaml.BaseLoader)  # noqa: S506


def test_real_data_runs_only_for_main_prs_and_manual_dispatch() -> None:
    """Keep the 120-minute real-data gate off develop pull requests and schedules."""
    triggers = load_workflow()["on"]

    assert set(triggers) == {"pull_request", "workflow_dispatch"}
    assert triggers["pull_request"]["branches"] == ["main"]
    # A PULL REQUEST CREATED READY NEVER FIRES ready_for_review, SO opened IS NEEDED TOO
    assert {"opened", "ready_for_review"} <= set(triggers["pull_request"]["types"])


def test_real_data_still_skips_draft_and_fork_pull_requests() -> None:
    """The job-level guard keeps drafts and forks off the runner but lets dispatch through."""
    guard = load_workflow()["jobs"]["real-data-tests"]["if"]

    assert "github.event_name != 'pull_request'" in guard
    assert "github.event.pull_request.draft == false" in guard
    assert "github.event.pull_request.head.repo.fork == false" in guard


def gate_env() -> dict[str, str]:
    """Return the environment of the gate job."""
    return load_workflow()["jobs"]["real-data-tests"]["env"]


def test_real_data_gate_reduces_one_stare_pair_and_the_nir_arm_of_one_offset() -> None:
    """The stare arms are one observation, and only the NIR arm of the offset is reduced (DY-2375)."""
    names = gate_env()["SOF_NAMES"].split()

    stareVis = [name for name in names if "_VIS_" in name and "_STARE_OBJ_" in name]
    stareNir = [name for name in names if "_NIR_" in name and "_STARE_OBJ_" in name]
    offsetScience = [name for name in names if "_OFFSET_OBJ_" in name]

    assert len(stareVis) == len(stareNir) == len(offsetScience) == 1
    assert "_NIR_" in offsetScience[0]
    assert len(names) == len(set(names)) == 3


def test_real_data_gate_joins_the_stare_pair_and_the_offset_with_the_join_recipe() -> None:
    """The join SOFs run through the join recipe, which does not reduce the arms of its SOF (DY-2375).

    `reduce sof` of a join SOF reduces every science SOF it lists first, so it would reduce the VIS arm of the
    offset, which the gate leaves out so that the offset gives a single-arm product.
    """
    env = gate_env()
    joinNames = env["JOIN_SOF_NAMES"].split()

    assert sorted(name.split("_JOIN_")[1].split("_")[0] for name in joinNames) == ["OFFSET", "STARE"]
    assert not set(joinNames) & set(env["SOF_NAMES"].split())
    assert all("_VISNIR_JOIN_" in name for name in joinNames)


def test_real_data_gate_runs_the_join_recipe_after_every_science_reduction() -> None:
    """The join reads the merged spectra of its arms, so the step that runs it comes after the reductions."""
    steps = load_workflow()["jobs"]["real-data-tests"]["steps"]
    script = next(step["run"] for step in steps if "JOIN_SOF_NAMES" in step.get("run", ""))

    assert script.index("reduce sof") < script.index("cl_utils join")
    assert "$JOIN_SOF_NAMES" in script
