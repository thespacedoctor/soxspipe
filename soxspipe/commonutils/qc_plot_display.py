"""
*Show each recorded QC plot in a window as the pipeline saves it, for `--showplots` (DY-1343)*

`--showplots` turns the display on once, at startup, for the whole process. From then on,
`toolkit.save_qc_plot`, the one function that saves a QC plot, shows the figure after it writes the PDF, and the
run waits until the window is closed. Debug plots never pass through `save_qc_plot`, so `--showplots` does not
show them.

The display is a process-wide mode because a serial run reduces every recipe in this process. Multiprocess and
watch runs refuse the flag (see `cl_parser`).
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from matplotlib.figure import Figure

# THE INTERACTIVE BACKENDS TRIED IN TURN; matplotlib REFUSES ONE THAT CANNOT RUN HERE (FOR EXAMPLE WITH NO DISPLAY)
INTERACTIVE_BACKENDS = ("macosx", "qtagg", "gtk4agg", "gtk3agg", "tkagg", "wxagg")

# THE BACKEND THE DISPLAY USES, OR None WHEN `--showplots` IS NOT IN USE
_ENABLED_BACKEND = None


class QcPlotDisplayError(RuntimeError):
    """*no interactive matplotlib backend can run, so `--showplots` cannot show plots*"""


def enable_qc_plot_display(backends: Sequence[str] = INTERACTIVE_BACKENDS) -> str:
    """*turn on the QC plot display, using the first interactive matplotlib backend that loads*

    **Key Arguments:**

    - ``backends`` -- the backends to try, in order. Default: `INTERACTIVE_BACKENDS`.

    **Return:**

    - ``backend`` -- the backend in use

    **Raises:**

    - `QcPlotDisplayError` when no backend loads, for example when there is no display

    **Usage:**

    ```python
    from soxspipe.commonutils import qc_plot_display
    qc_plot_display.enable_qc_plot_display()
    ```
    """
    global _ENABLED_BACKEND
    import matplotlib.pyplot as plt

    for backend in backends:
        try:
            plt.switch_backend(backend)
        except (ImportError, RuntimeError, ValueError):
            continue
        _ENABLED_BACKEND = backend
        return backend
    raise QcPlotDisplayError(
        "--showplots needs a display and an interactive matplotlib backend, and none is available "
        f"(tried {', '.join(backends)}). Run without --showplots and open the QC PDFs instead."
    )


def is_qc_plot_display_enabled() -> bool:
    """*return True when `--showplots` turned the QC plot display on*

    **Return:**

    - ``isEnabled`` -- True when saved QC plots are shown

    **Usage:**

    ```python
    if is_qc_plot_display_enabled():
        ...
    ```
    """
    return _ENABLED_BACKEND is not None


def show_qc_plot(figure: "Figure") -> None:
    """*show ``figure`` in a window and wait until it is closed, if the QC plot display is on*

    **Key Arguments:**

    - ``figure`` -- the matplotlib figure that was saved as a QC plot

    **Usage:**

    ```python
    show_qc_plot(fig)
    ```
    """
    if not is_qc_plot_display_enabled():
        return
    import matplotlib.pyplot as plt

    # MAKE THE SAVED FIGURE THE CURRENT ONE, SO IT IS THE FIGURE SHOWN IN FRONT
    if figure.number in plt.get_fignums():
        plt.figure(figure.number)
    plt.show(block=True)
