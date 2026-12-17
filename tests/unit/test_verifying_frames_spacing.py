"""The blank line before "# VERIFYING INPUT FRAMES", in the terminal and the recipe log (DY-2780)."""

from __future__ import annotations

import logging
from collections.abc import Iterator
from importlib import import_module
from pathlib import Path
from typing import Any
from unittest.mock import MagicMock

import pytest

from soxspipe import recipes
from soxspipe.commonutils import terminal_lines, toolkit
from soxspipe.commonutils.cli_colour import install_console_colour
from soxspipe.recipes import base_recipe
from tests.factories import TerminalStream, add_console_handler
from tests.factories.terminal_screen import screen_lines

pytestmark = pytest.mark.unit

RECIPE_NAMES = [
    "soxs_mbias",
    "soxs_mdark",
    "soxs_disp_solution",
    "soxs_order_centres",
    "soxs_mflat",
    "soxs_spatial_solution",
    "soxs_stare",
    "soxs_nod",
    "soxs_offset",
    "soxs_straighten",
]
BEFORE = "the line before"
OPENING = "# VERIFYING INPUT FRAMES"
ALL_GOOD = f"{OPENING} - ALL GOOD"
ERROR = f"{OPENING} - **ERROR**"


class _ConstructionStoppedError(Exception):
    """Raised by the stubbed frames once the verification of a recipe has passed."""


@pytest.fixture(name="outputs")
def recipe_outputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, file_logger: tuple[logging.Logger, Path]
) -> Iterator[tuple[logging.Logger, TerminalStream, Path]]:
    """Yield a logger that writes to a terminal and a recipe log, the terminal, and the path of the recipe log."""
    logger, _ = file_logger
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr(terminal_lines, "_isBulkWorker", False)
    add_console_handler(logger, terminal)
    install_console_colour(logger)
    toolkit.add_recipe_logger(logger, str(tmp_path / "product" / "A.fits"))
    logger.print(BEFORE)
    yield logger, terminal, tmp_path / "product" / "A.log"
    toolkit.remove_recipe_logger(logger)


def _construct(monkeypatch: pytest.MonkeyPatch, recipeName: str, log: logging.Logger, terminal: TerminalStream) -> None:
    """Construct a recipe against stubbed frames, as far as the end of its frame verification."""
    # SET HERE AND NOT IN THE FIXTURE, BECAUSE PYTEST REPLACES sys.stdout BETWEEN THE SETUP AND THE TEST
    monkeypatch.setattr("sys.stdout", terminal)
    frames = MagicMock()
    frames.summary = "SUMMARY TABLE"
    frames.sort.side_effect = _ConstructionStoppedError

    def fake_init(self: Any, log: logging.Logger, **kwargs: Any) -> None:
        self.log = log
        self.settings = MagicMock()
        self.kw = lambda name: name
        self.arm = "VIS"
        self.inst = "SOXS"
        self.recipeName = kwargs.get("recipeName")
        self.get_recipe_settings = MagicMock()

    monkeypatch.setattr(base_recipe, "__init__", fake_init)
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.set_of_files"),
        "set_of_files",
        lambda **kwargs: MagicMock(get=lambda: (frames, "SUPPLEMENTARY")),
    )
    getattr(recipes, recipeName)(log=log, settings={}, inputFrames="A.sof")


@pytest.mark.parametrize("recipeName", RECIPE_NAMES)
def test_one_blank_line_comes_before_the_all_good_line(
    monkeypatch: pytest.MonkeyPatch, outputs: tuple[logging.Logger, TerminalStream, Path], recipeName: str
) -> None:
    # ARRANGE
    log, terminal, recipeLog = outputs
    monkeypatch.setattr(getattr(recipes, recipeName), "verify_input_frames", lambda self: None)

    # ACT
    with pytest.raises(_ConstructionStoppedError):
        _construct(monkeypatch, recipeName, log, terminal)

    # ASSERT
    assert screen_lines(terminal.getvalue()) == [BEFORE, "", ALL_GOOD, ""]
    assert recipeLog.read_text() == f"{BEFORE}\n\n{OPENING}\n{ALL_GOOD}\n"


# `soxs_straighten` ACCEPTS ANY IMAGE TYPE AND RAISES FOR A MISSING 2D MAP WITHOUT PRINTING AN ERROR LINE
@pytest.mark.parametrize("recipeName", [name for name in RECIPE_NAMES if name != "soxs_straighten"])
def test_one_blank_line_comes_before_the_error_line(
    monkeypatch: pytest.MonkeyPatch, outputs: tuple[logging.Logger, TerminalStream, Path], recipeName: str
) -> None:
    # ARRANGE: TWO IMAGE TYPES THAT NO RECIPE ACCEPTS TOGETHER
    log, terminal, recipeLog = outputs
    monkeypatch.setattr(
        base_recipe, "_verify_input_frames_basics", lambda self: (["BIAS", "NONSENSE"], ["IMAGE"], ["NONSENSE"])
    )

    # ACT
    with pytest.raises(TypeError):
        _construct(monkeypatch, recipeName, log, terminal)

    # ASSERT
    assert screen_lines(terminal.getvalue())[:5] == [BEFORE, "", ERROR, "", "SUMMARY TABLE"]
    assert recipeLog.read_text().startswith(f"{BEFORE}\n\n{OPENING}\n{ERROR}\n\nSUMMARY TABLE\n")


def test_one_blank_line_comes_before_the_error_line_of_the_checks_common_to_every_recipe(
    monkeypatch: pytest.MonkeyPatch, outputs: tuple[logging.Logger, TerminalStream, Path]
) -> None:
    # ARRANGE
    log, terminal, _ = outputs

    def reject(self: Any) -> None:
        self._report_verification_error()
        raise TypeError("rejected")

    monkeypatch.setattr(base_recipe, "_verify_input_frames_basics", reject)

    # ACT
    with pytest.raises(TypeError):
        _construct(monkeypatch, "soxs_mbias", log, terminal)

    # ASSERT
    assert screen_lines(terminal.getvalue()) == [BEFORE, "", ERROR, "", ""]


def test_the_mbias_error_line_goes_to_the_recipe_log_and_not_to_the_error_log(
    monkeypatch: pytest.MonkeyPatch, outputs: tuple[logging.Logger, TerminalStream, Path]
) -> None:
    # ARRANGE
    log, terminal, recipeLog = outputs
    errorLog = recipeLog.with_name("A_ERROR.log")
    monkeypatch.setattr(
        base_recipe, "_verify_input_frames_basics", lambda self: (["BIAS", "NONSENSE"], ["IMAGE"], ["NONSENSE"])
    )

    # ACT
    with pytest.raises(TypeError):
        _construct(monkeypatch, "soxs_mbias", log, terminal)
    log.error("the reason")

    # ASSERT
    assert ERROR in recipeLog.read_text()
    assert "the reason" in errorLog.read_text()
    assert ERROR not in errorLog.read_text()
