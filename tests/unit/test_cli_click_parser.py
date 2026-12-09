"""*the click command line accepts every docopt command form and gives the handlers the same values (DY-2612)*

`LEGACY_USAGE` is the docopt usage block from `soxspipe/cl_utils.py` before the move to click. Only the four
longest option descriptions are cut short: docopt reads the option names, not their descriptions. Every command
form below is parsed by docopt with that block and by the new click parser, and the two arguments dictionaries
must match.
"""

from __future__ import annotations

from importlib import import_module

import pytest
from docopt import docopt

pytestmark = pytest.mark.unit

LEGACY_USAGE = """
Documentation for soxspipe can be found here: http://soxspipe.readthedocs.org

Usage:
    soxspipe --version
    soxspipe prep [<workspaceDirectory> --vlt --refresh]
    soxspipe [-qwpVm] reduce all [<workspaceDirectory> -b <batchSize> -c <cores> -s <pathToSettingsFile> --no-stack]
    soxspipe [-qxV] reduce sof <sofFile> [<workspaceDirectory> -s <pathToSettingsFile> --no-stack]
    soxspipe session ((ls|new|<sessionId>)|new <sessionId>)
    soxspipe list (ob|sof) [<workspaceDirectory> -s <pathToSettingsFile>]
    soxspipe raw sof <sofFile> [<workspaceDirectory> -s <pathToSettingsFile>]
    soxspipe check-phase3 <file>...
    soxspipe [-Vxd] mdark <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
    soxspipe [-Vxd] mbias <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
    soxspipe [-Vxd] disp_solution <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<ooww>]
    soxspipe [-Vxd] order_centres <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<ooww>]
    soxspipe [-Vxd] mflat <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
    soxspipe [-Vxd] spat_solution <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --poly=<oowwss>]
    soxspipe [-Vxd] (stare|stare_std) <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack]
    soxspipe [-Vxd] (nod|nod_std) <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack --stare]
    soxspipe [-Vxd] offset <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile> --no-stack]
    soxspipe [-Vxd] join <inputFrames> [-o <outputDirectory> -s <pathToSettingsFile>]
    soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]

Options:
    list ob                                list all observations within the workspace
    list sof                               list all science object SOF files within the workspace
    prep                                   prepare a folder of raw data (workspace) for data reduction
    session ls                             list all available data-reduction sessions in the workspace
    session new [<sessionId>]              start a new session, name it (A-Z, a-z, 0-9 and/or _; 16 chars max)
    session <sessionId>                    use an existing data-reduction session (use `session ls` to see all IDs)
    reduce all                             reduce all of the data in a workspace.
    reduce sof                             reduce a single science object SOF file.
    raw sof                                export all the raw frames needed to reduce a science object SOF file to...
    check-phase3                           check ESO Phase 3 products against the standard; exits 1 if any file fails

    mbias                                  the master bias recipe
    mdark                                  the master dark recipe
    mflat                                  the master flat recipe
    disp_solution                          the disp solution recipe
    order_centres                          the order centres recipe
    spat_solution                          the spatial solution recipe
    stare                                  reduce stare mode science frames
    nod                                    reduce nodding mode science frames
    stare_std                              reduce stare mode standard-star frames
    nod_std                                reduce nodding mode standard-star frames
    offset                                 reduce offset mode science frames
    join                                   join the UV-VIS and NIR spectra of one observation

    start                                   start the watch daemon
    stop                                    stop the watch daemon
    status                                  print the status of the watch daemon

    inputFrames                            path to a directory of frames or a set-of-files file

    -b, --batch                            reduce data in batches of <batchSize> recipes (only when reducing all data)
    -c, --cores <cores>                    number of reductions to run in parallel (only with -m)
    -d, --debug                            show debugging plots
    -h, --help                             show this help message
    -m, --multiprocess                     run reductions of recipe in parallel (experimental, use with caution and...
    -o, --output <outputDirectory>         the output directory for the recipe product
    -p, --prep                             prepare a workspace before reducing data
    -q, --quitOnFail                       stop the pipeline if a recipe fails
    -r, --refresh                          full refresh, backing up the database and restoring QC history and SOF s...
    -s, --settings <pathToSettingsFile>    the settings file
    -v, --version                          show version
    -V, --verbose                          more verbose output
    -w, --watch                            watch the workspace and reduce new raw data as it is added (similar to '...
    -x, --overwrite                        overwrite existing products
    --no-stack                             extract each frame or cycle on its own, not stacked (use -x to redo a SOF)
    --stare                                reduce nodding frames in stare mode (nod and nod_std only)
    --poly=<ORDERS>                        polynomial degrees (overrides parameters found in setting file). oowwss...
    --vlt                                  only use this flag if setting up a workspace on a VLT environment workst...
"""

RECIPES = ("mdark", "mbias", "mflat", "join")
POLY_RECIPES = ("disp_solution", "order_centres", "spat_solution")
STACKING_RECIPES = ("stare", "stare_std", "offset")
NOD_RECIPES = ("nod", "nod_std")


def _recipe_forms() -> list[list[str]]:
    forms = []
    for recipe in RECIPES + POLY_RECIPES + STACKING_RECIPES + NOD_RECIPES:
        forms += [
            [recipe, "frames.sof"],
            [recipe, "framesdir"],
            ["-Vxd", recipe, "frames.sof"],
            ["-V", "-x", recipe, "frames.sof", "-d"],
            [recipe, "frames.sof", "-o", "out", "-s", "s.yaml"],
            [recipe, "frames.sof", "--output=out", "--settings=s.yaml", "--verbose", "--overwrite", "--debug"],
            ["-s", "s.yaml", recipe, "frames.sof"],
        ]
    for recipe in POLY_RECIPES:
        forms += [[recipe, "frames.sof", "--poly=1234"], ["-x", recipe, "frames.sof", "-o", "out", "--poly", "345435"]]
    for recipe in STACKING_RECIPES:
        forms += [[recipe, "frames.sof", "--no-stack"], ["-Vx", recipe, "frames.sof", "--no-stack", "-o", "out"]]
    for recipe in NOD_RECIPES:
        forms += [
            [recipe, "frames.sof", "--stare"],
            [recipe, "frames.sof", "--no-stack", "--stare"],
            ["-V", recipe, "frames.sof", "-o", "out", "--stare"],
        ]
    return forms


COMMAND_FORMS = [
    ["prep"],
    ["prep", "ws"],
    ["prep", "ws", "--vlt"],
    ["prep", "--refresh"],
    ["prep", "-r"],
    ["prep", "ws", "--vlt", "--refresh"],
    ["reduce", "all"],
    ["reduce", "all", "ws"],
    ["-qwpVm", "reduce", "all"],
    ["-q", "-w", "-p", "-V", "-m", "reduce", "all", "ws"],
    ["reduce", "all", "ws", "-b", "5"],
    ["-m", "reduce", "all", "-c", "2"],
    ["-m", "reduce", "all", "--cores=3"],
    ["reduce", "all", "-s", "s.yaml"],
    ["reduce", "all", "--no-stack"],
    ["-m", "reduce", "all", "--no-stack", "-c", "2"],
    ["-q", "reduce", "all", "ws", "-s", "s.yaml", "--no-stack"],
    ["reduce", "all", "-V"],
    ["reduce", "all", "--quitOnFail", "--watch", "--prep", "--verbose", "--multiprocess"],
    ["reduce", "all", "ws", "-b", "5", "-c", "2", "-m", "-s", "s.yaml", "--no-stack"],
    ["reduce", "sof", "my.sof"],
    ["-qxV", "reduce", "sof", "my.sof"],
    ["-x", "reduce", "sof", "my.sof", "--no-stack"],
    ["reduce", "sof", "my.sof", "ws", "-s", "s.yaml", "--no-stack"],
    ["reduce", "sof", "my.sof", "--overwrite", "--quitOnFail", "--verbose"],
    ["session", "ls"],
    ["session", "new"],
    ["session", "new", "night1"],
    ["session", "night1"],
    ["list", "ob"],
    ["list", "sof"],
    ["list", "ob", "ws"],
    ["list", "sof", "ws", "-s", "s.yaml"],
    ["raw", "sof", "my.sof"],
    ["raw", "sof", "my.sof", "ws", "-s", "s.yaml"],
    ["check-phase3", "a.fits"],
    ["check-phase3", "a.fits", "b.fits", "c.fits"],
    ["watch", "start"],
    ["watch", "stop"],
    ["watch", "status"],
    ["watch", "start", "-s", "s.yaml"],
    ["-s", "s.yaml", "watch", "status"],
    *_recipe_forms(),
    # A CLUSTER OF SHORT FLAGS BEFORE THE COMMAND CAN END IN AN OPTION THAT TAKES A VALUE
    ["-Vs", "x.yaml", "mbias", "frames"],
    ["-Vxo", "out", "mbias", "frames"],
    ["-qs", "x.yaml", "reduce", "all", "ws"],
    ["-qVmc", "4", "reduce", "all", "ws"],
    ["-Vsx.yaml", "mbias", "frames"],
    # DOCOPT ACCEPTED A UNIQUE PREFIX OF A LONG OPTION
    ["disp_solution", "frames.sof", "--pol=3454"],
    ["mbias", "frames.sof", "--over"],
    ["stare", "frames.sof", "--no-st"],
    ["reduce", "all", "--multi", "--quit"],
    ["nod", "frames.sof", "--sta"],
    ["mbias", "frames.sof", "--out", "out"],
    # DOCOPT READ `-b` AS A FLAG AND `<batchSize>` AS A SECOND POSITIONAL ARGUMENT
    ["reduce", "all", "-b"],
    ["reduce", "all", "ws", "5", "-b"],
    ["reduce", "all", "ws1", "ws2"],
    ["reduce", "all", "-b", "5", "ws"],
    ["reduce", "all", "-b", "5"],
    ["reduce", "all", "--batch", "ws", "5"],
]

# FORMS THAT DOCOPT REFUSES; THE CLICK PARSER REFUSES THEM TOO
REFUSED_FORMS = [
    [],
    ["reduce"],
    ["reduce", "all", "-x"],
    ["-x", "reduce", "all"],
    ["mbias", "frames", "-q"],
    ["mbias", "frames", "--no-stack"],
    ["mbias", "frames", "--stare"],
    ["mbias", "frames", "--poly=12"],
    ["stare", "frames", "--stare"],
    ["prep", "--no-stack"],
    ["list", "ob", "-V"],
    ["list"],
    ["session"],
    ["session", "ls", "extra"],
    ["check-phase3"],
    ["watch"],
    ["watch", "restart"],
    ["mbias"],
    ["nosuchcommand"],
]


# KEYS FOR COMMANDS ADDED AFTER THE MOVE FROM DOCOPT, WITH THEIR VALUES WHEN THE COMMAND IS NOT USED
ADDED_AFTER_DOCOPT = {
    "docs": False,
    "<command>": [],
    "completion": False,
    "<shell>": None,
    "--showplots": False,
    "--noplots": False,
}


def _parse(argv: list[str]) -> dict[str, object]:
    clUtils = import_module("soxspipe.cl_utils")
    return clUtils.parse_command_line(argv)


@pytest.mark.parametrize("argv", COMMAND_FORMS, ids=" ".join)
def test_the_click_parser_gives_the_same_arguments_as_docopt(argv: list[str]) -> None:
    # ARRANGE
    expected = docopt(LEGACY_USAGE, argv=argv)

    # ACT
    parsed = _parse(argv)

    # ASSERT
    addedKeys = {key: parsed.pop(key, None) for key in ADDED_AFTER_DOCOPT}
    assert addedKeys == ADDED_AFTER_DOCOPT
    assert parsed == expected


@pytest.mark.parametrize("argv", REFUSED_FORMS, ids=lambda argv: " ".join(argv) or "no-arguments")
def test_the_click_parser_refuses_what_docopt_refuses(argv: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    # ARRANGE
    with pytest.raises(SystemExit):
        docopt(LEGACY_USAGE, argv=argv)

    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        _parse(argv)

    # ASSERT
    assert exitInfo.value.code == 1


@pytest.mark.parametrize("argv", [["--version"], ["-v"]])
def test_version_prints_the_soxspipe_version(argv: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    # ARRANGE
    from fundamentals.tools import package_version

    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        _parse(argv)

    # ASSERT
    assert exitInfo.value.code == 0
    assert capsys.readouterr().out == f"v{package_version('soxspipe')}\n"


@pytest.mark.parametrize(
    "argv", [["--help"], ["-h"], ["reduce", "--help"], ["reduce", "all", "-h"], ["mbias", "--help"]]
)
def test_help_exits_0(argv: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit) as exitInfo:
        _parse(argv)

    # ASSERT
    assert exitInfo.value.code == 0
    assert "Usage" in capsys.readouterr().out


def test_help_all_lists_every_command(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit):
        _parse(["--help-all"])

    # ASSERT
    helpText = capsys.readouterr().out
    for command in (
        "prep",
        "reduce",
        "session",
        "list",
        "raw",
        "check-phase3",
        "watch",
        *RECIPES,
        *POLY_RECIPES,
        *STACKING_RECIPES,
        *NOD_RECIPES,
    ):
        assert command in helpText


@pytest.mark.parametrize(
    "form",
    [
        "soxspipe prep [<workspaceDirectory>] [-r] [--vlt]",
        "soxspipe reduce all [<workspaceDirectory>] [<batchSize>]",
        "soxspipe reduce sof <sofFile> [<workspaceDirectory>]",
        "soxspipe session (ls|new [<sessionId>]|<sessionId>)",
        "soxspipe list (ob|sof) [<workspaceDirectory>] [-s <pathToSettingsFile>]",
        "soxspipe raw sof <sofFile> [<workspaceDirectory>] [-s <pathToSettingsFile>]",
        "soxspipe check-phase3 <file>...",
        "soxspipe disp_solution <inputFrames>",
        "soxspipe watch (start|stop|status) [-s <pathToSettingsFile>]",
    ],
)
def test_help_all_shows_every_command_form_with_its_options(form: str, capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit):
        _parse(["--help-all"])

    # ASSERT
    helpText = " ".join(capsys.readouterr().out.split())
    assert form in helpText


def test_help_all_lists_the_options_of_reduce_all(capsys: pytest.CaptureFixture[str]) -> None:
    # ACT
    with pytest.raises(SystemExit):
        _parse(["--help-all"])

    # ASSERT
    helpText = " ".join(capsys.readouterr().out.split())
    reduceAllForm = next(form for form in helpText.split("soxspipe ") if form.startswith("reduce all"))
    for option in ("[-qwpVmb]", "[-c <cores>]", "[-s <pathToSettingsFile>]", "[--no-stack]"):
        assert option in reduceAllForm


def test_cl_utils_no_longer_imports_docopt() -> None:
    # ARRANGE
    clUtils = import_module("soxspipe.cl_utils")

    # ASSERT
    assert "docopt" not in vars(clUtils)
    assert "Usage:" not in (clUtils.__doc__ or "")
