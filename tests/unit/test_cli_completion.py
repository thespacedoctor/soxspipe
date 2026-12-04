"""*tests for soxspipe shell completion in bash, zsh and fish (DY-2614)*

The tests drive click's completion the way each shell's script does: with the `_SOXSPIPE_COMPLETE` environment
variable and the words typed so far.
"""

from __future__ import annotations

import os
import sys
from importlib import import_module
from pathlib import Path

import pytest
from click.testing import CliRunner

from soxspipe.cl_parser import cli, parse_command_line

pytestmark = pytest.mark.unit

COMPLETE_VAR = "_SOXSPIPE_COMPLETE"
SHELLS = ("bash", "zsh", "fish")


def _completion_env(shell: str, words: list[str], incomplete: str) -> dict[str, str]:
    """*return the environment the completion script of ``shell`` sets for the words typed so far*"""
    line = " ".join(["soxspipe", *words, incomplete])
    if shell == "fish":
        return {COMPLETE_VAR: "fish_complete", "COMP_WORDS": line, "COMP_CWORD": incomplete}
    return {COMPLETE_VAR: f"{shell}_complete", "COMP_WORDS": line, "COMP_CWORD": str(len(words) + 1)}


def _parse_completions(shell: str, output: str) -> list[tuple[str, str]]:
    """*return the (type, value) pairs that the completion output of ``shell`` holds*"""
    # click PRINTS ONE EMPTY LINE WHEN IT HAS NOTHING TO OFFER
    if not output.strip():
        return []
    if shell == "zsh":
        lines = output.splitlines()
        return [(lines[index], lines[index + 1]) for index in range(0, len(lines), 3)]
    pairs = []
    for line in output.splitlines():
        completionType, value = line.split(",", 1)
        pairs.append((completionType, value.split("\t", 1)[0]))
    return pairs


def _complete(shell: str, words: list[str], incomplete: str = "") -> list[tuple[str, str]]:
    result = CliRunner().invoke(cli, [], prog_name="soxspipe", env=_completion_env(shell, words, incomplete))
    assert result.exit_code == 0, result.output
    return _parse_completions(shell, result.output)


def _values(shell: str, words: list[str], incomplete: str = "") -> list[str]:
    return [value for completionType, value in _complete(shell, words, incomplete) if completionType == "plain"]


def _types(shell: str, words: list[str], incomplete: str = "") -> list[str]:
    return [completionType for completionType, _ in _complete(shell, words, incomplete)]


@pytest.fixture
def workspace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """*a workspace folder with a database, two sessions, SOF files, a FITS file and a sub-folder*"""
    (tmp_path / "soxspipe.db").write_bytes(b"SQLite format 3\x00" + b"\x00" * 100)
    sessions = tmp_path / "sessions"
    for sessionId in ("base", "night2"):
        (sessions / sessionId).mkdir(parents=True)
    (sessions / ".sessionid").write_text("night2")
    (tmp_path / "sof").mkdir()
    (tmp_path / "mbias_uvb.sof").write_text("")
    (tmp_path / "mdark_nir.sof").write_text("")
    (tmp_path / "frame.fits").write_text("")
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.mark.parametrize("shell", SHELLS)
def test_every_command_completes_at_the_top_level(shell: str) -> None:
    # ACT
    values = _values(shell, [])

    # ASSERT
    for command in ("prep", "reduce", "session", "list", "watch", "mbias", "check-phase3", "docs", "completion"):
        assert command in values


@pytest.mark.parametrize("shell", SHELLS)
def test_subcommands_complete(shell: str) -> None:
    # ACT
    values = _values(shell, ["reduce"])

    # ASSERT
    assert values == ["all", "sof"]


@pytest.mark.parametrize("shell", SHELLS)
@pytest.mark.parametrize(
    ("words", "incomplete", "expected"),
    [
        (["reduce", "all"], "--m", "--multiprocess"),
        (["mbias", "frames.sof"], "--o", "--overwrite"),
        (["prep"], "--r", "--refresh"),
        (["nod", "frames.sof"], "--st", "--stare"),
    ],
)
def test_flags_complete(shell: str, words: list[str], incomplete: str, expected: str) -> None:
    # ACT
    values = _values(shell, words, incomplete)

    # ASSERT
    assert expected in values


@pytest.mark.parametrize("shell", SHELLS)
def test_session_ids_complete_from_the_workspace(shell: str, workspace: Path) -> None:
    # ACT
    values = _values(shell, ["session"])

    # ASSERT
    assert values == ["ls", "new", "base", "night2"]


@pytest.mark.parametrize("shell", SHELLS)
def test_session_ids_complete_from_a_prefix(shell: str, workspace: Path) -> None:
    # ACT
    values = _values(shell, ["session"], "ni")

    # ASSERT
    assert values == ["night2"]


@pytest.mark.parametrize("shell", SHELLS)
def test_nothing_completes_after_session_new(shell: str, workspace: Path) -> None:
    # ACT
    values = _values(shell, ["session", "new"])

    # ASSERT
    assert values == []


def test_session_completion_leaves_the_database_untouched(workspace: Path) -> None:
    # ARRANGE
    database = workspace / "soxspipe.db"
    before = (database.read_bytes(), database.stat().st_mtime_ns)
    filesBefore = sorted(workspace.rglob("*"))

    # ACT
    for shell in SHELLS:
        _values(shell, ["session"])

    # ASSERT
    assert (database.read_bytes(), database.stat().st_mtime_ns) == before
    assert sorted(workspace.rglob("*")) == filesBefore


@pytest.mark.parametrize("shell", SHELLS)
def test_session_completion_outside_a_workspace_offers_no_session_ids(
    shell: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    folder = tmp_path / "not_a_workspace"
    folder.mkdir()
    monkeypatch.chdir(folder)

    # ACT
    values = _values(shell, ["session"])

    # ASSERT
    assert values == ["ls", "new"]
    assert list(folder.iterdir()) == []


@pytest.mark.parametrize("shell", SHELLS)
@pytest.mark.parametrize("words", [["mbias"], ["stare"], ["reduce", "sof"], ["raw", "sof"]])
def test_sof_files_and_folders_complete_for_frames(shell: str, words: list[str], workspace: Path) -> None:
    # ACT
    completions = _complete(shell, words)

    # ASSERT
    assert [value for kind, value in completions if kind == "plain"] == ["mbias_uvb.sof", "mdark_nir.sof"]
    assert "dir" in [kind for kind, _ in completions]


@pytest.mark.parametrize("shell", SHELLS)
def test_sof_files_complete_from_a_prefix(shell: str, workspace: Path) -> None:
    # ACT
    values = _values(shell, ["mflat"], "mb")

    # ASSERT
    assert values == ["mbias_uvb.sof"]


@pytest.mark.parametrize("shell", SHELLS)
@pytest.mark.parametrize("words", [["prep"], ["reduce", "all"], ["list", "sof"], ["mbias", "f.sof", "-o"]])
def test_folders_complete_for_workspaces_and_output(shell: str, words: list[str], workspace: Path) -> None:
    # ACT
    kinds = _types(shell, words)

    # ASSERT
    assert kinds == ["dir"]


@pytest.mark.parametrize("shell", SHELLS)
@pytest.mark.parametrize("words", [["mbias", "f.sof", "-s"], ["reduce", "all", "--settings"], ["watch", "start", "-s"]])
def test_files_complete_for_the_settings_file(shell: str, words: list[str], workspace: Path) -> None:
    # ACT
    kinds = _types(shell, words)

    # ASSERT
    assert kinds == ["file"]


@pytest.mark.parametrize("shell", SHELLS)
def test_the_completion_command_prints_the_script(shell: str, capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        parse_command_line(["completion", shell])

    # ASSERT
    assert exitInfo.value.code == 0
    assert COMPLETE_VAR in capsys.readouterr().out


def test_completion_through_main_is_quiet_and_touches_nothing(
    workspace: Path, monkeypatch: pytest.MonkeyPatch, capfd: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    clUtils = import_module("soxspipe.cl_utils")
    filesBefore = sorted(workspace.rglob("*"))
    for name, value in _completion_env("bash", ["session"], "").items():
        monkeypatch.setenv(name, value)
    monkeypatch.setattr(sys, "argv", ["soxspipe"])

    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        clUtils.main()

    # ASSERT
    captured = capfd.readouterr()
    assert exitInfo.value.code == 0
    assert captured.out.splitlines() == ["plain,ls", "plain,new", "plain,base", "plain,night2"]
    assert captured.err == ""
    assert sorted(workspace.rglob("*")) == filesBefore
    assert os.environ[COMPLETE_VAR] == "bash_complete"
