"""
*Turn QC plot output off for a run: the `--noplots` command-line option and the `qc-plots` setting (DY-1327)*

With QC plots off, `toolkit.save_qc_plot`, the one function that saves a QC plot, writes no file, and the recipe
product table lists no QC plot (no row with the `PDF` file type). The figures are still drawn: only the saving,
which takes most of the plot time, is skipped. QC plots are on by default.

Each recipe applies the `qc-plots` setting when it is built. The switch is kept in an environment variable, so that
the worker processes a recipe starts (which are new interpreters) inherit it. `--noplots` sets the setting to False,
so the option wins over the settings file.
"""

import os
from collections.abc import Mapping
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import pandas as pd

QC_PLOTS_KEY = "qc-plots"
NO_QC_PLOTS_VARIABLE = "SOXSPIPE_NO_QC_PLOTS"
QC_PLOT_FILE_TYPE = "PDF"


def settings_without_qc_plots(settings: Mapping) -> dict:
    """*return a copy of the settings with QC plots turned off, as `--noplots` asks*

    **Key Arguments:**

    - ``settings`` -- the settings dictionary. It is not changed

    **Return:**

    - ``settings`` -- a shallow copy with `qc-plots` set to False

    **Usage:**

    ```python
    from soxspipe.commonutils.qc_plot_switch import settings_without_qc_plots
    settings = settings_without_qc_plots(settings)
    ```
    """
    return {**settings, QC_PLOTS_KEY: False}


def apply_qc_plot_setting(settings: Mapping) -> None:
    """*turn QC plot output on or off for this process and the workers it starts, from the `qc-plots` setting*

    A missing `qc-plots` key means on, so a workspace made before the setting existed still writes its plots.

    **Key Arguments:**

    - ``settings`` -- the settings dictionary

    **Raises:**

    - `ValueError` when `qc-plots` is not True or False

    **Usage:**

    ```python
    from soxspipe.commonutils.qc_plot_switch import apply_qc_plot_setting
    apply_qc_plot_setting(self.settings)
    ```
    """
    isOn = settings.get(QC_PLOTS_KEY, True)
    if not isinstance(isOn, bool):
        raise ValueError(f"The `{QC_PLOTS_KEY}` setting must be True or False, not {isOn!r}.")
    if isOn:
        os.environ.pop(NO_QC_PLOTS_VARIABLE, None)
    else:
        os.environ[NO_QC_PLOTS_VARIABLE] = "1"


def are_qc_plots_on() -> bool:
    """*return True when QC plots are saved and listed as products*

    **Return:**

    - ``isOn`` -- False when the `qc-plots` setting (or `--noplots`) turned QC plots off

    **Usage:**

    ```python
    if are_qc_plots_on():
        ...
    ```
    """
    return os.environ.get(NO_QC_PLOTS_VARIABLE) != "1"


def products_without_qc_plots(products: "pd.DataFrame") -> "pd.DataFrame":
    """*return the product table without its QC plot rows (the rows with the `PDF` file type)*

    **Key Arguments:**

    - ``products`` -- the recipe product table. It is not changed

    **Return:**

    - ``products`` -- a new table with the QC plot rows removed

    **Usage:**

    ```python
    self.products = products_without_qc_plots(self.products)
    ```
    """
    return products.loc[products["file_type"] != QC_PLOT_FILE_TYPE].copy()
