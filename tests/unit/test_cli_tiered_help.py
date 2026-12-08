"""*tests for the tiered soxspipe help, the per-command help and the `soxspipe docs` command (DY-2613)*"""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import pytest
from click.testing import CliRunner

from soxspipe import cl_help
from soxspipe.cl_parser import cli, command_paths, parse_command_line

pytestmark = pytest.mark.unit

REPO_ROOT = Path(__file__).resolve().parents[2]
DOCS_SOURCE = REPO_ROOT / "docs" / "source"

FIRST_GLANCE_COMMANDS = ("prep", "reduce", "session", "list")
OTHER_TOP_LEVEL_COMMANDS = (
    "raw",
    "check-phase3",
    "watch",
    "docs",
    "completion",
    "mbias",
    "mdark",
    "mflat",
    "disp_solution",
    "order_centres",
    "spat_solution",
    "stare",
    "stare_std",
    "nod",
    "nod_std",
    "offset",
    "join",
)
HELP_ALL_GROUPS = {
    "Workspace": ("prep", "session", "list"),
    "Reduction": ("reduce", "watch"),
    "Single recipes": (
        "mdark",
        "mbias",
        "disp_solution",
        "order_centres",
        "mflat",
        "spat_solution",
        "stare",
        "stare_std",
        "nod",
        "nod_std",
        "offset",
        "join",
    ),
    "Tools": ("raw", "check-phase3", "docs", "completion"),
}
ESCAPE = "\x1b"


def _help(words: list[str], env: dict[str, str] | None = None) -> str:
    """*return the help output of `soxspipe <words>`, as a pipe receives it*"""
    result = CliRunner().invoke(cli, words, prog_name="soxspipe", env=env or {}, terminal_width=100)
    assert result.exception is None or isinstance(result.exception, SystemExit), result.output
    return result.output


def _command_names_in_panels(helpText: str) -> list[str]:
    """*return the first word of every row of the panels of a rich-click help page*"""
    rows = re.findall(r"^│ (\S+)", helpText, flags=re.MULTILINE)
    return [row for row in rows if not row.startswith("-")]


def _leaf_paths() -> list[tuple[str, ...]]:
    return [path for path in command_paths() if path and not hasattr(_command(path), "commands")]


def _command(path: tuple[str, ...]):
    command = cli
    for name in path:
        command = command.commands[name]
    return command


@pytest.mark.parametrize("words", [["--help"], ["-h"], []])
def test_the_first_glance_help_lists_only_the_common_commands(words: list[str]) -> None:
    # ACT
    helpText = _help(words)

    # ASSERT
    assert sorted(_command_names_in_panels(helpText)) == sorted(FIRST_GLANCE_COMMANDS)
    assert "soxspipe --help-all" in helpText


def test_the_first_glance_help_shows_the_forms_of_the_common_commands_only() -> None:
    # ACT
    helpText = " ".join(_help(["--help"]).split())

    # ASSERT
    assert "soxspipe reduce all [<workspaceDirectory>]" in helpText
    assert "soxspipe watch" not in helpText
    assert "soxspipe mbias" not in helpText


def test_the_first_glance_help_example_runs_the_reductions_in_parallel() -> None:
    # ACT
    helpText = " ".join(_help(["--help"]).split())

    # ASSERT
    assert "soxspipe reduce all . -m" in helpText


def test_the_multiprocess_flag_help_says_it_runs_reductions_in_parallel_and_not_that_it_is_experimental() -> None:
    # ACT
    helpText = " ".join(_help(["reduce", "all", "--help"]).split())

    # ASSERT
    assert "experimental" not in helpText.lower()
    assert "use with caution" not in helpText
    assert "run the reductions of each recipe in parallel" in helpText


def test_help_all_lists_every_command_once_in_its_group() -> None:
    # ACT
    helpText = _help(["--help-all"])

    # ASSERT
    names = _command_names_in_panels(helpText)
    assert sorted(names) == sorted(FIRST_GLANCE_COMMANDS + OTHER_TOP_LEVEL_COMMANDS)
    for groupName, commands in HELP_ALL_GROUPS.items():
        panel = helpText.split(f" {groupName} ", 1)[1].split("╰", 1)[0]
        assert _command_names_in_panels(panel) == list(commands)


def test_help_all_shows_every_command_form() -> None:
    # ACT
    helpText = " ".join(_help(["--help-all"]).split())

    # ASSERT
    assert "soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]" in helpText
    assert "soxspipe mbias <inputFrames>" in helpText


def test_help_all_exits_with_status_0(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        parse_command_line(["--help-all"])

    # ASSERT
    assert exitInfo.value.code == 0
    assert "Single recipes" in capsys.readouterr().out


@pytest.mark.parametrize("path", [path for path in command_paths() if path], ids=" ".join)
def test_every_command_help_has_a_summary_examples_and_a_docs_link(path: tuple[str, ...]) -> None:
    # ACT
    helpText = _help([*path, "--help"])

    # ASSERT
    summary = helpText.split("Usage:", 1)[1].splitlines()[2].strip()
    assert summary, helpText
    assert "Examples:" in helpText
    assert f"Docs: {cl_help.docs_url(path)}" in helpText


@pytest.mark.parametrize("path", _leaf_paths(), ids=" ".join)
def test_every_command_help_groups_its_options(path: tuple[str, ...]) -> None:
    # ACT
    helpText = _help([*path, "--help"])

    # ASSERT
    assert " Common options " in helpText
    assert " Options " not in helpText
    if any(param.param_type_name == "argument" for param in _command(path).params):
        assert " Arguments " in helpText


@pytest.mark.parametrize(
    ("path", "advancedOption"),
    [(("reduce", "all"), "--multiprocess"), (("mbias",), "--debug"), (("disp_solution",), "--poly")],
)
def test_rarely_used_options_sit_in_the_advanced_group(path: tuple[str, ...], advancedOption: str) -> None:
    # ACT
    helpText = _help([*path, "--help"])

    # ASSERT
    advancedPanel = helpText.split(" Advanced options ", 1)[1].split("╰", 1)[0]
    assert advancedOption in advancedPanel


@pytest.mark.parametrize(
    "example", [example for examples in cl_help.EXAMPLES.values() for example in examples], ids=str
)
def test_every_help_example_runs_against_the_parser(example: str) -> None:
    # ARRANGE
    words = shlex.split(example)
    assert words[0] == "soxspipe"

    # ACT
    try:
        arguments = parse_command_line(words[1:])
    except SystemExit as error:
        # A COMMAND THAT DOES ITS WORK WHILE THE COMMAND LINE IS READ (`completion`) EXITS WITH STATUS 0
        arguments = {} if error.code == 0 else None

    # ASSERT
    assert isinstance(arguments, dict)


def test_every_command_has_examples() -> None:
    # ASSERT
    assert {" ".join(path) for path in command_paths()} - {""} <= set(cl_help.EXAMPLES)


@pytest.mark.parametrize("path", command_paths(), ids=lambda path: " ".join(path) or "soxspipe")
def test_every_docs_url_points_to_a_page_in_the_docs(path: tuple[str, ...]) -> None:
    # ARRANGE
    url = cl_help.docs_url(path)

    # ACT
    page = url.removeprefix(cl_help.DOCS_BASE_URL).split("#", 1)[0].removeprefix("/").removesuffix(".html")

    # ASSERT
    assert url.startswith(cl_help.DOCS_BASE_URL)
    assert (DOCS_SOURCE / f"{page or 'index'}.md").is_file(), url


@pytest.mark.parametrize("words", [["--help"], ["--help-all"], ["reduce", "all", "--help"], ["mbias", "--help"]])
def test_piped_help_has_no_escape_codes_and_plain_urls(words: list[str]) -> None:
    # ACT
    helpText = _help(words)

    # ASSERT
    assert ESCAPE not in helpText
    assert cl_help.DOCS_BASE_URL in helpText


def test_no_color_help_on_a_terminal_has_no_escape_codes(capsys: pytest.CaptureFixture[str], monkeypatch) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")
    monkeypatch.setattr("sys.stdout.isatty", lambda: True, raising=False)

    # ACT
    with pytest.raises(SystemExit):
        parse_command_line(["mbias", "--help"])

    # ASSERT
    helpText = capsys.readouterr().out
    assert ESCAPE not in helpText
    assert cl_help.docs_url(("mbias",)) in helpText


@pytest.mark.parametrize(
    ("words", "expectedUrl"),
    [
        ([], cl_help.DOCS_BASE_URL + "/"),
        (["reduce"], cl_help.docs_url(("reduce",))),
        (["reduce", "all"], cl_help.docs_url(("reduce", "all"))),
        (["mbias"], cl_help.docs_url(("mbias",))),
    ],
)
def test_the_docs_command_opens_the_page_of_the_command(
    words: list[str], expectedUrl: str, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    openedUrls = []
    monkeypatch.setattr(cl_help.webbrowser, "open", lambda url: openedUrls.append(url) or True)

    # ACT
    status = cl_help.open_docs(words)

    # ASSERT
    assert status == 0
    assert openedUrls == [expectedUrl]
    assert expectedUrl in capsys.readouterr().out


def test_the_docs_command_prints_the_url_when_no_browser_is_available(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    def no_browser(url: str) -> bool:
        raise cl_help.webbrowser.Error("could not locate runnable browser")

    monkeypatch.setattr(cl_help.webbrowser, "open", no_browser)

    # ACT
    status = cl_help.open_docs(["prep"])

    # ASSERT
    assert status == 0
    assert cl_help.docs_url(("prep",)) in capsys.readouterr().out


def test_the_docs_command_refuses_an_unknown_command(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    status = cl_help.open_docs(["nonsense"])

    # ASSERT
    assert status == 1
    assert "nonsense" in capsys.readouterr().err


@pytest.mark.parametrize(("argv", "words"), [(["docs"], []), (["docs", "reduce", "all"], ["reduce", "all"])])
def test_the_docs_command_parses(argv: list[str], words: list[str]) -> None:
    # ACT
    arguments = parse_command_line(argv)

    # ASSERT
    assert arguments["docs"] is True
    assert arguments["<command>"] == words


def test_soxspipe_docs_opens_the_page_without_touching_the_workspace(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    import sys
    from importlib import import_module

    clUtils = import_module("soxspipe.cl_utils")
    openedUrls = []
    monkeypatch.setattr(cl_help.webbrowser, "open", lambda url: openedUrls.append(url) or True)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["soxspipe", "docs", "reduce"])
    filesBefore = sorted(tmp_path.rglob("*"))

    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        clUtils.main()

    # ASSERT
    assert exitInfo.value.code == 0
    assert openedUrls == [cl_help.docs_url(("reduce",))]
    assert sorted(tmp_path.rglob("*")) == filesBefore


def test_a_repeatable_argument_shows_one_ellipsis_in_its_usage_form() -> None:
    # ACT
    helpText = " ".join(_help(["--help-all"]).split())

    # ASSERT
    assert "soxspipe docs [<command>...]" in helpText
    assert "[<command>...]..." not in helpText
