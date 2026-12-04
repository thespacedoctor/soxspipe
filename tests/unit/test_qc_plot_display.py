"""*tests for `--showplots`: each recorded QC plot is shown in a window as it is saved (DY-1343)*"""

from __future__ import annotations

import re
import sys
from importlib import import_module
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import pytest

from soxspipe.commonutils import qc_plot_display
from soxspipe.commonutils.toolkit import save_qc_plot

pytestmark = pytest.mark.unit

REPO_ROOT = Path(__file__).resolve().parents[2]
PACKAGE_ROOT = REPO_ROOT / "soxspipe"
SHOWPLOTS_MESSAGE = "--showplots needs a serial run"


@pytest.fixture
def shown_figures(monkeypatch: pytest.MonkeyPatch) -> list[object]:
    """*record each figure `plt.show` is asked to show, without opening a window*"""
    shown = []
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: shown.append(plt.gcf()))
    return shown


@pytest.fixture
def display_on(monkeypatch: pytest.MonkeyPatch) -> None:
    """*turn the QC plot display on, as `--showplots` does, without switching the backend*"""
    monkeypatch.setattr(qc_plot_display, "_ENABLED_BACKEND", "agg")


def _pdf_without_dates(path: Path) -> bytes:
    return re.sub(rb"/CreationDate \(D:[^)]*\)", b"", path.read_bytes())


def test_a_saved_qc_plot_is_not_shown_without_showplots(tmp_path: Path, shown_figures: list[object]) -> None:
    # ARRANGE
    plt.figure()
    plt.plot([1, 2], [3, 4])

    # ACT
    save_qc_plot(str(tmp_path / "plot.pdf"))
    plt.close("all")

    # ASSERT
    assert shown_figures == []


def test_a_saved_qc_plot_is_shown_with_showplots(tmp_path: Path, shown_figures: list[object], display_on: None) -> None:
    # ARRANGE
    figure = plt.figure()
    plt.figure()

    # ACT
    save_qc_plot(str(tmp_path / "plot.pdf"), figure=figure)
    plt.close("all")

    # ASSERT
    assert shown_figures == [figure]
    assert (tmp_path / "plot.pdf").is_file()


def test_the_saved_pdf_is_the_same_with_and_without_showplots(
    tmp_path: Path, shown_figures: list[object], monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    def draw_and_save(path: Path) -> None:
        figure = plt.figure(figsize=(4, 3))
        plt.plot([1, 2, 3], [3, 1, 2])
        save_qc_plot(str(path), figure=figure)
        plt.close("all")

    # ACT
    draw_and_save(tmp_path / "off.pdf")
    monkeypatch.setattr(qc_plot_display, "_ENABLED_BACKEND", "agg")
    draw_and_save(tmp_path / "on.pdf")

    # ASSERT
    assert _pdf_without_dates(tmp_path / "off.pdf") == _pdf_without_dates(tmp_path / "on.pdf")
    assert len(shown_figures) == 1


@pytest.mark.parametrize(("dpi", "bboxInches"), [(None, "tight"), (360, None), (120, "tight")])
def test_save_qc_plot_forwards_only_the_keywords_a_site_uses(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, dpi: int | None, bboxInches: str | None
) -> None:
    # ARRANGE
    figure = plt.figure()
    calls = []
    monkeypatch.setattr(figure, "savefig", lambda path, **kwargs: calls.append(kwargs))

    # ACT
    save_qc_plot(str(tmp_path / "plot.pdf"), dpi=dpi, bboxInches=bboxInches, figure=figure)
    plt.close("all")

    # ASSERT
    expected = {"format": "pdf"}
    if dpi is not None:
        expected["dpi"] = dpi
    if bboxInches is not None:
        expected["bbox_inches"] = bboxInches
    assert calls == [expected]


def test_every_qc_pdf_is_saved_through_the_one_helper() -> None:
    # ARRANGE
    allowed = {
        PACKAGE_ROOT / "commonutils" / "toolkit.py",
        # THE PHASE 3 PREVIEW IS A PNG PRODUCT, NOT A QC PLOT
        PACKAGE_ROOT / "commonutils" / "phase3_preview.py",
    }

    # ACT
    offenders = [
        f"{path.relative_to(REPO_ROOT)}:{number}"
        for path in PACKAGE_ROOT.rglob("*.py")
        if "tests" not in path.parts and path not in allowed
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1)
        if "savefig(" in line and not line.lstrip().startswith("#")
    ]

    # ASSERT
    assert offenders == []


def test_enabling_the_display_picks_the_first_backend_that_loads(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    tried = []

    def switch_backend(name: str) -> None:
        tried.append(name)
        if name != "tkagg":
            raise ImportError(f"no {name}")

    monkeypatch.setattr(plt, "switch_backend", switch_backend)
    monkeypatch.setattr(qc_plot_display, "_ENABLED_BACKEND", None)

    # ACT
    backend = qc_plot_display.enable_qc_plot_display(("macosx", "qtagg", "tkagg"))

    # ASSERT
    assert backend == "tkagg"
    assert tried == ["macosx", "qtagg", "tkagg"]
    assert qc_plot_display.is_qc_plot_display_enabled()


def test_enabling_the_display_without_an_interactive_backend_fails_clearly(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    def switch_backend(name: str) -> None:
        raise ImportError("headless")

    monkeypatch.setattr(plt, "switch_backend", switch_backend)
    monkeypatch.setattr(qc_plot_display, "_ENABLED_BACKEND", None)

    # ACT
    with pytest.raises(qc_plot_display.QcPlotDisplayError) as errorInfo:
        qc_plot_display.enable_qc_plot_display()

    # ASSERT
    assert "--showplots" in str(errorInfo.value)
    assert "display" in str(errorInfo.value)
    assert not qc_plot_display.is_qc_plot_display_enabled()


def test_a_recipe_keeps_the_interactive_backend_with_showplots(
    monkeypatch: pytest.MonkeyPatch, display_on: None
) -> None:
    # ARRANGE
    baseRecipe = import_module("soxspipe.recipes.base_recipe")
    chosen = []
    monkeypatch.setattr(matplotlib, "use", chosen.append)

    # ACT
    baseRecipe.choose_matplotlib_backend(debug=False)

    # ASSERT
    assert chosen == []


@pytest.mark.parametrize(("debug", "expected"), [(False, ["Agg"]), (True, ["TkAgg"])])
def test_a_recipe_chooses_its_backend_as_before_without_showplots(
    monkeypatch: pytest.MonkeyPatch, debug: bool, expected: list[str]
) -> None:
    # ARRANGE
    baseRecipe = import_module("soxspipe.recipes.base_recipe")
    chosen = []
    monkeypatch.setattr(matplotlib, "use", chosen.append)

    # ACT
    baseRecipe.choose_matplotlib_backend(debug=debug)

    # ASSERT
    assert chosen == expected


def _parse(argv: list[str]) -> dict[str, object]:
    from soxspipe.cl_parser import parse_command_line

    return parse_command_line(argv)


@pytest.mark.parametrize(
    "argv",
    [
        ["mbias", "frames.sof", "--showplots"],
        ["join", "frames.sof", "--showplots"],
        ["reduce", "all", "--showplots"],
        ["reduce", "sof", "frames.sof", "--showplots"],
    ],
)
def test_showplots_is_accepted_on_serial_commands(argv: list[str]) -> None:
    # ACT
    arguments = _parse(argv)

    # ASSERT
    assert arguments["--showplots"] is True


@pytest.mark.parametrize(
    "argv",
    [
        ["reduce", "all", "-m", "--showplots"],
        ["reduce", "all", "--watch", "--showplots"],
        ["watch", "start", "--showplots"],
    ],
)
def test_showplots_is_refused_outside_a_serial_run(argv: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        _parse(argv)

    # ASSERT
    assert exitInfo.value.code == 1
    assert SHOWPLOTS_MESSAGE in capsys.readouterr().err


def test_main_turns_the_display_on_before_reducing(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # ARRANGE
    clUtils = import_module("soxspipe.cl_utils")
    calls = []

    def fail_to_enable() -> str:
        calls.append("enable")
        raise qc_plot_display.QcPlotDisplayError("--showplots needs a display")

    monkeypatch.setattr(qc_plot_display, "enable_qc_plot_display", fail_to_enable)
    monkeypatch.setattr(clUtils, "soxspipe_tools", lambda **kwargs: pytest.fail("a reduction started"))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["soxspipe", "mbias", "frames.sof", "--showplots"])

    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        clUtils.main()

    # ASSERT
    assert exitInfo.value.code == 1
    assert calls == ["enable"]


def test_the_display_is_off_unless_turned_on() -> None:
    # ASSERT
    assert not qc_plot_display.is_qc_plot_display_enabled()
    assert matplotlib.get_backend()


@pytest.mark.parametrize("argv", [["reduce", "sof", "watch", ".", "--showplots"], ["mbias", "watch", "--showplots"]])
def test_a_file_or_folder_called_watch_does_not_refuse_showplots(argv: list[str]) -> None:
    # ACT
    arguments = _parse(argv)

    # ASSERT
    assert arguments["--showplots"] is True


def test_showplots_is_refused_for_watch_after_a_leading_option(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        _parse(["-s", "mine.yaml", "watch", "start", "--showplots"])

    # ASSERT
    assert exitInfo.value.code == 1
    assert SHOWPLOTS_MESSAGE in capsys.readouterr().err


@pytest.mark.parametrize(("isDisplayOn", "expected"), [(True, True), (False, False)])
def test_a_recipe_runs_its_own_steps_in_this_process_with_showplots(
    isDisplayOn: bool, expected: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A QC plot saved in a recipe's worker process could not be shown, so `--showplots` turns them off."""
    # ARRANGE
    baseRecipe = import_module("soxspipe.recipes.base_recipe")
    monkeypatch.setattr(qc_plot_display, "_ENABLED_BACKEND", "agg" if isDisplayOn else None)

    # ACT
    turnOffMP = baseRecipe.recipe_turns_off_multiprocessing(False)

    # ASSERT
    assert turnOffMP is expected
