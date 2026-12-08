"""
*The content of the soxspipe help: command groups, examples, docs pages and the `soxspipe docs` command*

`cl_parser` builds the command line and reads its help content from here (DY-2613).
"""

import contextlib
import sys
import webbrowser
from collections.abc import Sequence

from fundamentals.click_tools import docs_link

DOCS_BASE_URL = "https://soxspipe.readthedocs.io/en/main"

# THE COMMANDS `soxspipe --help` SHOWS; `soxspipe --help-all` SHOWS EVERY COMMAND IN THESE GROUPS
FIRST_GLANCE_COMMANDS = ("prep", "reduce", "session", "list")
RECIPE_COMMANDS = (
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
)
HELP_ALL_GROUPS = {
    "Workspace": ("prep", "session", "list"),
    "Reduction": ("reduce", "watch"),
    "Single recipes": RECIPE_COMMANDS,
    "Tools": ("raw", "check-phase3", "docs", "completion"),
}

# OPTIONS THAT SIT IN THE "Advanced options" GROUP OF A COMMAND'S HELP; EVERY OTHER OPTION IS COMMON
ADVANCED_OPTIONS = frozenset(
    ("--debug", "--poly", "--multiprocess", "--cores", "--batch", "--no-stack", "--stare", "--vlt")
)

_WORKSPACE_PAGE = "user_manual/preparing_a_workspace"
_REDUCE_PAGE = "user_manual/reductions/reduce_command"
_WATCH_PAGE = "user_manual/reductions/automatic_reductions"
_USAGE_PAGE = "usage"
# THE RECIPE PAGE NAMES THAT DIFFER FROM THE COMMAND NAME. THE USER MANUAL HAS NO PAGE FOR THE JOIN RECIPE, SO
# THE DESIGN MANUAL PAGE, THE CLOSEST, IS USED
_RECIPE_PAGE_EXCEPTIONS = {
    "spat_solution": "user_manual/reductions/recipes/soxs_spatial_solution",
    "join": "recipes/soxs_join",
}
_RECIPE_PAGES = {
    name: _RECIPE_PAGE_EXCEPTIONS.get(name, f"user_manual/reductions/recipes/soxs_{name}") for name in RECIPE_COMMANDS
}

# THE DOCS PAGE OF EVERY COMMAND, KEYED BY ITS COMMAND PATH. WHERE NO PAGE COVERS A COMMAND, THE CLOSEST PAGE
# IS USED: `session` (PREPARING A WORKSPACE), `raw` (THE FAQ), `check-phase3` AND `docs` (THE USAGE PAGE)
DOCS_PAGES = {
    "": "",
    "prep": _WORKSPACE_PAGE,
    "reduce": _REDUCE_PAGE,
    "reduce all": _REDUCE_PAGE,
    "reduce sof": _REDUCE_PAGE,
    "session": _WORKSPACE_PAGE,
    "list": _WORKSPACE_PAGE,
    "list ob": _WORKSPACE_PAGE,
    "list sof": _WORKSPACE_PAGE,
    "raw": "faq",
    "raw sof": "faq",
    "check-phase3": _USAGE_PAGE,
    **_RECIPE_PAGES,
    "watch": _WATCH_PAGE,
    "watch start": _WATCH_PAGE,
    "watch stop": _WATCH_PAGE,
    "watch status": _WATCH_PAGE,
    "docs": _USAGE_PAGE,
    "completion": "user_manual/installation",
}

SOF_EXAMPLE = "20260128T075112_NIR_3_STARE-OBJ_SLIT1_0_600_0S_SOXS_PAQS135626+042348.sof"

# ONE TO THREE EXAMPLES FOR EVERY COMMAND, KEYED BY ITS COMMAND PATH. A TEST RUNS EACH ONE THROUGH THE PARSER
EXAMPLES = {
    "": ("soxspipe prep .", "soxspipe reduce all . -m", "soxspipe list sof ."),
    "prep": ("soxspipe prep .", "soxspipe prep /data/soxs/night1", "soxspipe prep . --refresh"),
    "reduce": ("soxspipe reduce all .", f"soxspipe reduce sof {SOF_EXAMPLE} ."),
    "reduce all": ("soxspipe reduce all .", "soxspipe reduce all . -q", "soxspipe reduce all . -m -c 4"),
    "reduce sof": (f"soxspipe reduce sof {SOF_EXAMPLE} .", f"soxspipe reduce sof {SOF_EXAMPLE} . -x"),
    "session": ("soxspipe session ls", "soxspipe session new night2", "soxspipe session night2"),
    "list": ("soxspipe list ob .", "soxspipe list sof ."),
    "list ob": ("soxspipe list ob .",),
    "list sof": ("soxspipe list sof .",),
    "raw": (f"soxspipe raw sof {SOF_EXAMPLE} .",),
    "raw sof": (f"soxspipe raw sof {SOF_EXAMPLE} .",),
    "check-phase3": ("soxspipe check-phase3 product.fits", "soxspipe check-phase3 products/*.fits"),
    **{
        name: (f"soxspipe {name} sof/{name}.sof", f"soxspipe {name} sof/{name}.sof -x -o products")
        for name in RECIPE_COMMANDS
        if name != "disp_solution"
    },
    "disp_solution": (
        "soxspipe disp_solution sof/disp_solution.sof",
        "soxspipe disp_solution sof/disp_solution.sof --poly=3454",
    ),
    "watch": ("soxspipe watch start", "soxspipe watch status", "soxspipe watch stop"),
    "watch start": ("soxspipe watch start",),
    "watch stop": ("soxspipe watch stop",),
    "watch status": ("soxspipe watch status",),
    "docs": ("soxspipe docs", "soxspipe docs reduce all"),
    "completion": ("soxspipe completion bash", "soxspipe completion zsh", "soxspipe completion fish"),
}


def docs_url(path: Sequence[str]) -> str:
    """*return the docs URL of a command*

    **Key Arguments:**

    - ``path`` -- the command names, for example ``("reduce", "all")``; empty for the docs home page

    **Return:**

    - ``url`` -- the URL of the command's docs page

    **Raises:**

    - `KeyError` when the path names no soxspipe command

    **Usage:**

    ```python
    docs_url(("reduce", "all"))  # "https://soxspipe.readthedocs.io/en/main/user_manual/reductions/reduce_command.html"
    ```
    """
    page = DOCS_PAGES[" ".join(path)]
    return f"{DOCS_BASE_URL}/{page}.html" if page else f"{DOCS_BASE_URL}/"


def examples_text(path: Sequence[str]) -> str:
    """*return the examples block of a command's help; `\\b` keeps the line breaks*

    **Key Arguments:**

    - ``path`` -- the command names, for example ``("reduce", "all")``; empty for the top-level help

    **Return:**

    - ``text`` -- the examples block, ready to append to the help text

    **Usage:**

    ```python
    examples_text(("prep",))
    ```
    """
    lines = "\n".join(f"  {example}" for example in EXAMPLES[" ".join(path)])
    return f"\b\nExamples:\n{lines}"


def docs_epilog(path: Sequence[str]) -> str:
    """*return the docs line of a command's help: a clickable link on a terminal, the plain URL otherwise*

    **Key Arguments:**

    - ``path`` -- the command names; empty for the docs home page

    **Return:**

    - ``line`` -- ``Docs: <url>``

    **Usage:**

    ```python
    docs_epilog(("mbias",))
    ```
    """
    url = docs_url(path)
    return f"Docs: {docs_link(url, text=url)}"


def open_docs(words: Sequence[str]) -> int:
    """*open the docs page of a command in the default browser, and print its URL*

    **Key Arguments:**

    - ``words`` -- the command names after `soxspipe docs`; empty for the docs home page

    **Return:**

    - ``status`` -- 0, or 1 when the words name no soxspipe command

    **Usage:**

    ```python
    open_docs(["reduce", "all"])
    ```
    """
    try:
        url = docs_url(words)
    except KeyError:
        print(
            f"`{' '.join(words)}` is not a soxspipe command; run `soxspipe --help-all` to list them.", file=sys.stderr
        )
        return 1
    print(url)
    # WITH NO BROWSER, THE PRINTED URL IS ENOUGH
    with contextlib.suppress(webbrowser.Error):
        webbrowser.open(url)
    return 0
