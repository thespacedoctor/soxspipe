"""Contracts for the real-data acceptance workflow triggers."""

import re
from datetime import datetime
from pathlib import Path

import pytest
import yaml

from tests.real_data.phase3_products import STARE_NIR_SOF, STARE_VIS_SOF

pytestmark = pytest.mark.unit

WORKFLOW_PATH = Path(__file__).parents[2] / ".github" / "workflows" / "real-data-tests.yml"

# `<YYYYMMDDTHHMMSS>_<ARM>_..._<MODE>_OBJ_..._SOXS_<OBJECT>.sof` OF A SCIENCE SOF
_SCIENCE_SOF_PATTERN = re.compile(
    r"(?P<stamp>\d{8}T\d{6})_(?P<arm>VIS|NIR)_.*_(?P<mode>[A-Z]+)_OBJ_.*_SOXS_(?P<object>.+)\.sof"
)
# `<YYYYMMDDTHHMMSS>_VISNIR_JOIN_<MODE>_<OBJECT>.sof` OF A JOIN SOF
_JOIN_SOF_PATTERN = re.compile(r"(?P<stamp>\d{8}T\d{6})_VISNIR_JOIN_(?P<mode>[A-Z]+)_(?P<object>.+)\.sof")
STAMP_FORMAT = "%Y%m%dT%H%M%S"
# THE TWO ARMS OF ONE TEMPLATE RUN START WITHIN SECONDS OF EACH OTHER
MAX_ARM_START_GAP_SECONDS = 60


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


def _join_mode(name: str) -> str:
    """Return the observing mode in the name of a join SOF."""
    match = _JOIN_SOF_PATTERN.fullmatch(name)
    assert match, f"{name} is not a join SOF name"
    return match["mode"]


def _normalised_object(name: str) -> str:
    # THE DATA ORGANISER WRITES `CD-325613` IN A SCIENCE SOF AND `CD_32_5613` IN A JOIN SOF
    return re.sub(r"[^A-Za-z0-9]", "", name).upper()


def gate_env() -> dict[str, str]:
    """Return the environment of the gate job."""
    return load_workflow()["jobs"]["real-data-tests"]["env"]


def join_step_script() -> str:
    """Return the shell script of the workflow step that runs the join SOFs."""
    steps = load_workflow()["jobs"]["real-data-tests"]["steps"]
    return next(step["run"] for step in steps if "JOIN_SOF_NAMES" in step.get("run", ""))


def test_real_data_gate_reduces_one_stare_pair_and_the_nir_arm_of_one_offset() -> None:
    """The stare arms are one observation, and only the NIR arm of the offset is reduced (DY-2375)."""
    # ARRANGE
    names = gate_env()["SOF_NAMES"].split()

    # ACT
    stareVis = [name for name in names if "_VIS_" in name and "_STARE_OBJ_" in name]
    stareNir = [name for name in names if "_NIR_" in name and "_STARE_OBJ_" in name]
    offsetScience = [name for name in names if "_OFFSET_OBJ_" in name]

    # ASSERT
    assert len(stareVis) == len(stareNir) == len(offsetScience) == 1
    assert "_NIR_" in offsetScience[0]
    assert len(names) == len(set(names)) == 3


def test_real_data_gate_reduces_the_stare_sofs_that_the_acceptance_tests_name() -> None:
    """The workflow pins the same two stare SOFs as the acceptance tests (DY-2375)."""
    # ACT
    names = set(gate_env()["SOF_NAMES"].split())

    # ASSERT
    assert {STARE_VIS_SOF, STARE_NIR_SOF} <= names


def test_real_data_gate_stare_arms_share_an_object_a_mode_and_a_start() -> None:
    """The two stare SOFs are the arms of one template run, so they name one object and mode, started together."""
    # ARRANGE
    names = gate_env()["SOF_NAMES"].split()
    stareArms = [_SCIENCE_SOF_PATTERN.fullmatch(name) for name in names if "_STARE_OBJ_" in name]

    # ACT
    arms = {match["arm"]: match for match in stareArms if match}
    startGap = abs(
        datetime.strptime(arms["VIS"]["stamp"], STAMP_FORMAT) - datetime.strptime(arms["NIR"]["stamp"], STAMP_FORMAT)
    )

    # ASSERT
    assert len(stareArms) == len(arms) == 2
    assert arms["VIS"]["object"] == arms["NIR"]["object"]
    assert arms["VIS"]["mode"] == arms["NIR"]["mode"] == "STARE"
    assert startGap.total_seconds() <= MAX_ARM_START_GAP_SECONDS


def test_real_data_gate_joins_the_stare_pair_and_the_offset_with_the_join_recipe() -> None:
    """The join SOFs run through the join recipe, which does not reduce the arms of its SOF (DY-2375).

    The gate leaves the VIS arm of the offset out so that the offset gives a single-arm product. Since DY-2592
    `reduce sof` of a join SOF runs the join only, so the gate calls `reduce sof` for the join SOFs too.
    """
    # ARRANGE
    env = gate_env()
    joinNames = env["JOIN_SOF_NAMES"].split()

    # ACT
    modes = sorted(_join_mode(name) for name in joinNames)

    # ASSERT
    assert modes == ["OFFSET", "STARE"]
    assert not set(joinNames) & set(env["SOF_NAMES"].split())


def test_real_data_gate_stare_join_sof_belongs_to_the_stare_pair() -> None:
    """The stare join SOF is named from the stare pair: its mode and object, and the start of its first arm."""
    # ARRANGE
    stareJoin = next(name for name in gate_env()["JOIN_SOF_NAMES"].split() if _join_mode(name) == "STARE")
    join = _JOIN_SOF_PATTERN.fullmatch(stareJoin)
    arms = [_SCIENCE_SOF_PATTERN.fullmatch(name) for name in (STARE_VIS_SOF, STARE_NIR_SOF)]

    # ACT
    firstArmStamp = min(arm["stamp"] for arm in arms)

    # ASSERT
    assert join["stamp"] == firstArmStamp
    assert _normalised_object(join["object"]) == _normalised_object(arms[0]["object"])


def test_real_data_gate_runs_the_join_recipe_after_every_science_reduction() -> None:
    """The join reads the merged spectra of its arms, so the step that runs it comes after the reductions."""
    # ARRANGE
    script = join_step_script()

    # ACT
    reduceAt = script.index("reduce sof")
    joinAt = script.index("for join_sof_name")

    # ASSERT
    assert reduceAt < joinAt
    assert "$JOIN_SOF_NAMES" in script


def test_real_data_gate_reduces_each_join_sof_with_reduce_sof_and_calls_no_recipe_directly() -> None:
    """Each join SOF goes through `reduce sof`, which runs the join only (DY-2592)."""
    # ARRANGE
    script = join_step_script()

    # ACT
    joinLoop = script[script.index("for join_sof_name") :]

    # ASSERT
    assert 'reduce sof "$join_sof_name"' in joinLoop
    assert "cl_utils join" not in script


def test_real_data_gate_fails_the_step_when_a_piped_join_fails() -> None:
    """The join output is piped into tee, so `pipefail` must be set before the join runs or a failed join passes."""
    # ARRANGE
    script = join_step_script()

    # ACT
    pipefailAt = script.index("set -o pipefail")
    joinAt = script.index("for join_sof_name")
    joinCommand = next(line for line in script[joinAt:].splitlines() if "reduce sof" in line)

    # ASSERT
    assert pipefailAt < joinAt
    assert "| tee" in joinCommand
    assert " -q " in joinCommand
