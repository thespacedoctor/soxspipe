"""Contracts for the changelog guard of the release workflow."""

import subprocess
from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.unit

WORKFLOW_PATH = Path(__file__).parents[2] / ".github" / "workflows" / "publish.yml"
GUARD_STEP = "Reject changelog files that were not joined"


def _guard_command() -> str:
    """Return the `run` command of the guard step in the `check` job."""
    workflow = yaml.load(WORKFLOW_PATH.read_text(), Loader=yaml.BaseLoader)  # noqa: S506
    return next(step["run"] for step in workflow["jobs"]["check"]["steps"] if step.get("name") == GUARD_STEP)


@pytest.mark.parametrize(("fragment", "status"), [(None, 0), ("DY-1.md", 1)])
def test_release_stops_while_a_ticket_changelog_file_is_left(tmp_path, fragment, status):
    """A fragment left on main would be missing from the release notes."""
    (tmp_path / "changes").mkdir()
    (tmp_path / "changes" / "README.md").write_text("x\n")
    if fragment:
        (tmp_path / "changes" / fragment).write_text("* **FIXED**: a\n")

    result = subprocess.run(  # noqa: S603
        ["/bin/bash", "-c", _guard_command()], cwd=tmp_path, capture_output=True, text=True, check=False
    )

    assert result.returncode == status, result.stdout + result.stderr
