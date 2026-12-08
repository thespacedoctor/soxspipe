"""*tests for the report that `soxspipe prep` prints before and after it prepares a workspace (DY-2655)*"""

from __future__ import annotations

import io
import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.data_organiser import data_organiser, print_incomplete_sets_report
from tests.factories import TerminalStream, workspace_layout

pytestmark = [pytest.mark.unit, pytest.mark.usefixtures("colour_allowed")]

ESCAPE = "\x1b"
YELLOW = "\x1b[33m"
CYAN_BOLD = "\x1b[1;36m"
RESET = "\x1b[0m"
PREPARED_HEADER = "THE `workspace` WORKSPACE HAS BEEN PREPARED FOR DATA-REDUCTION"


def _organiser(rootDir: str, log: Any, monkeypatch: pytest.MonkeyPatch) -> data_organiser:
    """Return an organiser over ``rootDir`` that is ready to print its report."""
    organiser = data_organiser(log=log, rootDir=rootDir, dbConnect=False)
    organiser.conn = sqlite3.connect(":memory:")
    monkeypatch.setattr(organiser, "get_incomplete_sets_report", lambda: (None, None))
    return organiser


def _report(rootDir: str, log: Any, monkeypatch: pytest.MonkeyPatch, stream: io.StringIO) -> str:
    """Print the prepare report of the workspace to ``stream`` and return what was printed."""
    organiser = _organiser(rootDir, log, monkeypatch)
    monkeypatch.setattr("sys.stdout", stream)
    organiser._print_prepare_report()
    return stream.getvalue()


def test_the_report_header_names_the_workspace_folder_when_prep_is_run_on_the_current_folder(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.chdir(workspace_layout(tmp_path).root)

    # ACT
    output = _report(".", log, monkeypatch, TerminalStream(isTerminal=False))

    # ASSERT
    assert f"\n{PREPARED_HEADER}\n\n" in output


def test_the_report_names_the_raw_folder_as_raw_whatever_the_current_folder(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    layout = workspace_layout(tmp_path)
    monkeypatch.chdir(tmp_path)

    # ACT
    output = _report(str(layout.root), log, monkeypatch, TerminalStream(isTerminal=False))

    # ASSERT
    assert "   - `raw/`: nested folders, ordered by date, containing raw-frames.\n" in output
    assert "links to" not in output
    assert str(tmp_path) not in output


@pytest.mark.parametrize("isTerminal", [False, True], ids=["plain", "colour"])
def test_the_report_names_the_link_target_when_raw_is_a_symbolic_link(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, isTerminal: bool
) -> None:
    # ARRANGE
    layout = workspace_layout(tmp_path)
    monkeypatch.chdir(layout.root)
    organiser = _organiser(".", log, monkeypatch)
    # THE --vlt PATH LINKS raw TO THE VLT FOLDER AFTER THE ORGANISER IS BUILT, AND RESOLVES rawDir TO THAT FOLDER
    vltRaw = tmp_path / "vlt-data-raw"
    vltRaw.mkdir()
    layout.raw.rmdir()
    layout.raw.symlink_to(vltRaw)
    organiser.rawDir = str(layout.raw.resolve())
    stream = TerminalStream(isTerminal=isTerminal)
    monkeypatch.setattr("sys.stdout", stream)

    # ACT
    organiser._print_prepare_report()
    output = stream.getvalue()

    # ASSERT
    name = f"{CYAN_BOLD}`raw/`{RESET}" if isTerminal else "`raw/`"
    expected = f"   - {name} (links to {vltRaw.resolve()}): nested folders, ordered by date, containing raw-frames.\n"
    assert expected in output


def test_the_report_colours_its_header_and_the_names_it_lists_on_a_terminal(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.chdir(workspace_layout(tmp_path).root)

    # ACT
    output = _report(".", log, monkeypatch, TerminalStream(isTerminal=True))

    # ASSERT
    assert f"\n{YELLOW}{PREPARED_HEADER}{RESET}\n\n" in output
    assert f"   - {CYAN_BOLD}`backups/`{RESET}: copies of `soxspipe.db`" in output
    assert f"   - {CYAN_BOLD}`raw/`{RESET}: nested folders" in output
    assert f"   - {CYAN_BOLD}`soxspipe.db`{RESET}: a sqlite database" in output


@pytest.mark.parametrize("isTerminal", [False, True], ids=["not a terminal", "NO_COLOR"])
def test_the_report_has_no_colour_codes_off_a_terminal_or_with_no_color(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, isTerminal: bool
) -> None:
    # ARRANGE
    monkeypatch.chdir(workspace_layout(tmp_path).root)
    if isTerminal:
        monkeypatch.setenv("NO_COLOR", "1")

    # ACT
    output = _report(".", log, monkeypatch, TerminalStream(isTerminal=isTerminal))

    # ASSERT
    assert PREPARED_HEADER in output
    assert ESCAPE not in output


def test_the_opening_header_names_the_workspace_folder_and_is_followed_by_a_blank_line(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.chdir(workspace_layout(tmp_path).root)
    organiser = _organiser(".", log, monkeypatch)
    stream = TerminalStream(isTerminal=False)
    monkeypatch.setattr("sys.stdout", stream)

    # ACT
    organiser._print_prepare_header()

    # ASSERT
    assert stream.getvalue() == "PREPARING THE `workspace` WORKSPACE FOR DATA-REDUCTION\n\n"


def test_the_opening_header_is_coloured_on_a_terminal(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.chdir(workspace_layout(tmp_path).root)
    organiser = _organiser(".", log, monkeypatch)
    stream = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stdout", stream)

    # ACT
    organiser._print_prepare_header()

    # ASSERT
    assert stream.getvalue() == f"{YELLOW}PREPARING THE `workspace` WORKSPACE FOR DATA-REDUCTION{RESET}\n\n"


@pytest.mark.parametrize(("isTerminal", "painted"), [(True, True), (False, False)], ids=["terminal", "not a terminal"])
def test_the_cannot_be_reduced_headers_are_coloured_only_on_a_terminal(
    monkeypatch: pytest.MonkeyPatch, isTerminal: bool, painted: bool
) -> None:
    # ARRANGE
    stream = TerminalStream(isTerminal=isTerminal)
    monkeypatch.setattr("sys.stdout", stream)
    sets = pd.DataFrame({"sof": ["A.sof"]})

    # ACT
    print_incomplete_sets_report(sets, sets)

    # ASSERT
    output = stream.getvalue()
    assert (f"{YELLOW}CALIBRATIONS BLOCKING THESE DATA SETS:{RESET}" in output) is painted
    assert (f"{YELLOW}SOME CALIBRATION FRAMES ARE NOT PRESENT" in output) is painted
    assert ("CALIBRATIONS BLOCKING THESE DATA SETS:" in output) is True
