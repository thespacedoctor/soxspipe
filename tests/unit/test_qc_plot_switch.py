"""*tests for `--noplots` and the `qc-plots` setting: a run that writes no QC plot files and lists none (DY-1327)*"""

from __future__ import annotations

import multiprocessing
import os
from collections.abc import Iterator
from importlib import import_module
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
import pytest
import yaml

from soxspipe.commonutils import qc_plot_switch
from soxspipe.commonutils.toolkit import save_qc_plot
from soxspipe.recipes import base_recipe
from tests.factories import product_table, qc_table

pytestmark = pytest.mark.unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SETTINGS_FILES = ("soxs_default_settings.yaml", "xsh_default_settings.yaml")


@pytest.fixture(autouse=True)
def plots_on_around_each_test() -> Iterator[None]:
    """*every test starts with QC plots on, and QC plots are on again after it, so no later test loses its plots*"""
    os.environ.pop(qc_plot_switch.NO_QC_PLOTS_VARIABLE, None)
    yield
    os.environ.pop(qc_plot_switch.NO_QC_PLOTS_VARIABLE, None)


def _saved_plot(tmp_path: Path) -> tuple[Path, str]:
    plotPath = tmp_path / "plot.pdf"
    plt.figure()
    plt.plot([1, 2], [3, 4])
    returned = save_qc_plot(str(plotPath))
    plt.close("all")
    return plotPath, returned


def test_a_qc_plot_is_saved_when_the_settings_do_not_name_qc_plots(tmp_path: Path) -> None:
    # ARRANGE
    qc_plot_switch.apply_qc_plot_setting({})

    # ACT
    plotPath, _ = _saved_plot(tmp_path)

    # ASSERT
    assert plotPath.exists()


def test_no_qc_plot_file_is_written_when_qc_plots_is_false(tmp_path: Path) -> None:
    # ARRANGE
    qc_plot_switch.apply_qc_plot_setting({"qc-plots": False})

    # ACT
    plotPath, returned = _saved_plot(tmp_path)

    # ASSERT
    assert not plotPath.exists()
    assert returned == str(plotPath)


def test_a_later_recipe_with_qc_plots_true_saves_plots_again(tmp_path: Path) -> None:
    # ARRANGE
    qc_plot_switch.apply_qc_plot_setting({"qc-plots": False})

    # ACT
    qc_plot_switch.apply_qc_plot_setting({"qc-plots": True})
    plotPath, _ = _saved_plot(tmp_path)

    # ASSERT
    assert plotPath.exists()


@pytest.mark.parametrize("value", ["False", 0, None])
def test_a_qc_plots_value_that_is_not_true_or_false_is_refused(value: object) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="qc-plots"):
        qc_plot_switch.apply_qc_plot_setting({"qc-plots": value})


def test_settings_without_qc_plots_returns_a_copy_and_leaves_the_settings_unchanged() -> None:
    # ARRANGE
    settings = {"qc-plots": True, "instrument": "soxs"}

    # ACT
    changed = qc_plot_switch.settings_without_qc_plots(settings)

    # ASSERT
    assert changed == {"qc-plots": False, "instrument": "soxs"}
    assert settings == {"qc-plots": True, "instrument": "soxs"}


def _child_reports_qc_plots(queue: Any) -> None:
    queue.put(qc_plot_switch.are_qc_plots_on())


def test_a_spawned_worker_process_inherits_qc_plots_off() -> None:
    # ARRANGE
    qc_plot_switch.apply_qc_plot_setting({"qc-plots": False})
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()

    # ACT
    worker = context.Process(target=_child_reports_qc_plots, args=(queue,))
    worker.start()
    childSaysOn = queue.get(timeout=60)
    worker.join(timeout=60)

    # ASSERT
    assert childSaysOn is False


def _recipe_with_a_qc_plot_product(log: Any) -> base_recipe:
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.verbose = True
    recipe.conn = None
    recipe.sofName = "synthetic"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.recipeName = "soxs-mbias"
    recipe.inst = "xsh"
    recipe.recipeSettings = {}
    recipe.qc = qc_table()
    plotRow = product_table().assign(
        product_label="BIAS_QC_PLOT", file_name="bias.pdf", file_type="PDF", file_path="qc/bias.pdf", label="QC"
    )
    recipe.products = pd.concat([product_table(), plotRow], ignore_index=True)
    return recipe


def test_the_product_table_lists_no_qc_plot_when_qc_plots_is_false(log: Any) -> None:
    # ARRANGE
    qc_plot_switch.apply_qc_plot_setting({"qc-plots": False})
    recipe = _recipe_with_a_qc_plot_product(log)

    # ACT
    recipe.report_output()

    # ASSERT
    assert recipe.products["file_type"].tolist() == ["FITS"]


def test_the_product_table_keeps_its_qc_plots_by_default(log: Any) -> None:
    # ARRANGE
    recipe = _recipe_with_a_qc_plot_product(log)

    # ACT
    recipe.report_output()

    # ASSERT
    assert sorted(recipe.products["file_type"].tolist()) == ["FITS", "PDF"]


@pytest.mark.parametrize("fileName", SETTINGS_FILES)
def test_the_default_settings_turn_qc_plots_on(fileName: str) -> None:
    # ARRANGE
    settings = yaml.safe_load((REPO_ROOT / "soxspipe" / fileName).read_text())

    # ASSERT
    assert settings["qc-plots"] is True


@pytest.mark.parametrize(
    "argv",
    [
        ["stare", "frames.sof", "--noplots"],
        ["nod", "frames.sof", "--noplots"],
        ["mbias", "frames.sof", "--noplots"],
        ["reduce", "all", "--noplots"],
        ["reduce", "sof", "my.sof", "--noplots"],
    ],
    ids=" ".join,
)
def test_the_recipe_and_reduce_commands_take_noplots(argv: list[str]) -> None:
    # ACT
    arguments = import_module("soxspipe.cl_parser").parse_command_line(argv)

    # ASSERT
    assert arguments["--noplots"] is True


def test_noplots_with_showplots_is_refused(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as raised:
        import_module("soxspipe.cl_parser").parse_command_line(["stare", "frames.sof", "--noplots", "--showplots"])

    # ASSERT
    assert raised.value.code == 1
    assert "--noplots" in capsys.readouterr().err


def test_the_noplots_flag_overrides_a_settings_file_that_turns_qc_plots_on() -> None:
    # ARRANGE
    clUtils = import_module("soxspipe.cl_utils")
    settings = {"qc-plots": True}

    # ACT
    switched = clUtils._settings_with_command_line_switches({"nostackFlag": False, "noplotsFlag": True}, settings)

    # ASSERT
    assert switched["qc-plots"] is False
    assert settings["qc-plots"] is True


def test_without_noplots_the_settings_file_decides() -> None:
    # ARRANGE
    clUtils = import_module("soxspipe.cl_utils")

    # ACT
    switched = clUtils._settings_with_command_line_switches(
        {"nostackFlag": False, "noplotsFlag": False}, {"qc-plots": False}
    )

    # ASSERT
    assert switched["qc-plots"] is False
