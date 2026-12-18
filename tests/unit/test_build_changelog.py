"""*tests for the per-ticket changelog files and the script that joins them at release*"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from tests.unit._tools_loader import load_tool

pytestmark = pytest.mark.unit

REPO_ROOT = Path(__file__).resolve().parents[2]


build_changelog = load_tool("build_changelog")
check_changelog = load_tool("check_changelog")

CHANGELOG = """# Release Notes

* **FEATURE**: old feature
* **FIXED**: old fix

## v1.0.0 - January 1, 2026

* **FIXED**: released fix
"""


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """*a repository root with a changelog and an empty fragment folder*"""
    (tmp_path / "CHANGES.md").write_text(CHANGELOG, encoding="utf-8")
    (tmp_path / "changes").mkdir()
    (tmp_path / "changes" / "README.md").write_text("How to add an entry.\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _add_fragment(repo: Path, name: str, text: str) -> Path:
    path = repo / "changes" / name
    path.write_text(text, encoding="utf-8")
    return path


def test_build_puts_fragments_in_the_unreleased_block_sorted_by_type(repo):
    _add_fragment(repo, "DY-2.md", "* **TEST**: new test (DY-2)\n* **FEATURE**: new feature (DY-2)\n")
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    assert build_changelog.main([]) == 0

    assert (repo / "CHANGES.md").read_text(encoding="utf-8") == (
        "# Release Notes\n\n"
        "* **FEATURE**: old feature\n"
        "* **FEATURE**: new feature (DY-2)\n"
        "* **FIXED**: old fix\n"
        "* **FIXED**: new fix (DY-1)\n"
        "* **TEST**: new test (DY-2)\n\n"
        "## v1.0.0 - January 1, 2026\n\n"
        "* **FIXED**: released fix\n"
    )


def test_build_removes_the_fragments_and_keeps_the_readme(repo):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    build_changelog.main([])

    assert [path.name for path in (repo / "changes").iterdir()] == ["README.md"]


def test_build_fills_an_empty_unreleased_block(repo):
    (repo / "CHANGES.md").write_text("# Release Notes\n\n## v1.0.0 - x\n\n* **FIXED**: a\n", encoding="utf-8")
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    assert build_changelog.main([]) == 0

    assert (repo / "CHANGES.md").read_text(encoding="utf-8") == (
        "# Release Notes\n\n* **FIXED**: new fix (DY-1)\n\n## v1.0.0 - x\n\n* **FIXED**: a\n"
    )


def test_build_without_fragments_leaves_the_changelog_alone(repo):
    assert build_changelog.main([]) == 0

    assert (repo / "CHANGES.md").read_text(encoding="utf-8") == CHANGELOG


@pytest.mark.parametrize(
    "text",
    [
        "* **FIX**: unknown type\n",
        "- **FIXED**: wrong bullet\n",
        "* **FIXED**: wrapped\n  onto a second line\n",
        "",
        "\n",
    ],
)
def test_build_changes_nothing_when_a_fragment_is_malformed(repo, text):
    fragment = _add_fragment(repo, "DY-1.md", text)

    assert build_changelog.main([]) == 1

    assert (repo / "CHANGES.md").read_text(encoding="utf-8") == CHANGELOG
    assert fragment.exists()


def test_build_stops_when_prose_would_be_lost_from_the_unreleased_block(repo, capsys):
    text = CHANGELOG.replace("* **FIXED**: old fix\n", "Some prose.\n")
    (repo / "CHANGES.md").write_text(text, encoding="utf-8")
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    assert build_changelog.main([]) == 1

    assert (repo / "CHANGES.md").read_text(encoding="utf-8") == text
    assert "Some prose." in capsys.readouterr().out


def test_build_reports_a_changelog_it_cannot_write(repo, monkeypatch, capsys):
    fragment = _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    def _refuse(*args, **kwargs):
        raise PermissionError("read-only")

    monkeypatch.setattr(Path, "write_text", _refuse)

    assert build_changelog.main([]) == 2

    assert fragment.exists()
    assert "read-only" in capsys.readouterr().err


def test_check_accepts_well_formed_fragments(repo):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    assert check_changelog.main(["CHANGES.md"]) == 0


def test_check_rejects_a_malformed_fragment_and_names_the_line(repo, capsys):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: good\n* **FIX**: bad\n")

    assert check_changelog.main(["CHANGES.md"]) == 1

    assert "DY-1.md: line 2" in capsys.readouterr().out


def test_check_rejects_a_fragment_bullet_already_in_the_unreleased_block(repo, capsys):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: old fix\n")

    assert check_changelog.main(["CHANGES.md"]) == 1

    assert "DY-1.md" in capsys.readouterr().out


def test_check_rejects_the_same_bullet_in_two_fragments(repo, capsys):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: same\n")
    _add_fragment(repo, "DY-2.md", "* **FIXED**: same\n")

    assert check_changelog.main(["CHANGES.md"]) == 1

    output = capsys.readouterr().out
    assert "DY-1.md" in output and "DY-2.md" in output


def test_check_allows_a_fragment_bullet_that_an_older_release_has(repo):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: released fix\n")

    assert check_changelog.main(["CHANGES.md"]) == 0


def test_check_returns_two_for_a_fragment_that_is_not_utf8(repo, capsys):
    (repo / "changes" / "DY-1.md").write_bytes(b"* **FIXED**: \xff\n")

    assert check_changelog.main(["CHANGES.md"]) == 2

    assert "DY-1.md" in capsys.readouterr().err


def test_the_repository_changelog_and_fragments_pass_the_check(monkeypatch):
    monkeypatch.chdir(REPO_ROOT)

    assert check_changelog.main(["CHANGES.md"]) == 0


def test_build_runs_as_a_script(repo):
    _add_fragment(repo, "DY-1.md", "* **FIXED**: new fix (DY-1)\n")

    result = subprocess.run(  # noqa: S603
        [sys.executable, str(REPO_ROOT / "tools" / "build_changelog.py")],
        cwd=repo,
        env=dict(os.environ),
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "new fix (DY-1)" in (repo / "CHANGES.md").read_text(encoding="utf-8")
