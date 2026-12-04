"""
*The soxspipe command line, built with click and rich-click*

`parse_command_line` turns the command-line words into the docopt-style arguments dictionary that `cl_utils.main`
has always used (`--settings`, `<inputFrames>`, `reduce`, ...), so the command handlers did not change when the
command line moved from docopt to click (DY-2612).
"""

from collections.abc import Callable, Sequence

import click
import rich_click
from fundamentals.click_tools import (
    arguments_from_context,
    configure_rich_click,
    settings_option,
    verbose_option,
    version_option,
)

DOCS_URL = "http://soxspipe.readthedocs.org"

# THE WORDS `session` TAKES BEFORE A SESSION ID
SESSION_LIST_WORD = "ls"
SESSION_NEW_WORD = "new"
MAX_SESSION_WORDS = 2

# THE WIDTH OF THE HELP TEXT IN THE DOCS USAGE PAGE
HELP_PAGE_WIDTH = 100

# A CLICK DECORATOR THAT ADDS AN OPTION OR ARGUMENT TO A COMMAND
Decorator = Callable[[Callable], Callable]


class ordered_group(rich_click.RichGroup):
    """*a rich-click group that lists its commands in the order they were added, and reads the command line as
    docopt did*

    docopt read an option wherever it was on the command line, so `soxspipe -qV reduce all` and
    `soxspipe reduce all -qV` were the same command, and it took a unique prefix of a long option (`--over`). The
    top-level group rewrites the command line into the form click reads (see `normalise_command_line`).
    """

    def list_commands(self, ctx: click.Context | None) -> list[str]:
        return list(self.commands)

    def parse_args(self, ctx: click.Context, args: list[str]) -> list[str]:
        if ctx.parent is None:
            args = normalise_command_line(self, args)
        return super().parse_args(ctx, args)


def _all_options(command: click.Command) -> list[click.Option]:
    """*return every option of ``command`` and of the commands below it*"""
    options = [param for param in command.params if isinstance(param, click.Option)]
    for subcommand in getattr(command, "commands", {}).values():
        options += _all_options(subcommand)
    return options


def _long_names(options: Sequence[click.Option]) -> set[str]:
    return {name for option in options for name in option.opts if name.startswith("--")}


def _expand_long_prefix(word: str, longNames: set[str]) -> str:
    """*return ``word`` with a unique prefix of a long option name written in full, as docopt allowed*

    **Key Arguments:**

    - ``word`` -- one command-line word, for example ``--over`` or ``--pol=3454``
    - ``longNames`` -- the long option names that can complete it

    **Return:**

    - ``word`` -- the word with the full option name, or unchanged when it is not a unique prefix
    """
    if not word.startswith("--") or word == "--":
        return word
    name, separator, value = word.partition("=")
    if name in longNames:
        return word
    matches = [longName for longName in longNames if longName.startswith(name)]
    if len(matches) != 1:
        return word
    return matches[0] + separator + value


def _takes_a_value(word: str, valueOptions: set[str]) -> bool:
    """*return True when the option word ends in an option that takes its value from the next word*

    A cluster of short flags (``-Vs``) takes the next word when its last letter is an option that takes a value.
    A word with the value attached (``-sx.yaml``, ``--settings=x.yaml``) does not.
    """
    if word.startswith("--"):
        return "=" not in word and word in valueOptions
    for position, letter in enumerate(word[1:], start=1):
        if f"-{letter}" in valueOptions:
            return position == len(word) - 1
    return False


def normalise_command_line(rootGroup: click.Group, args: Sequence[str]) -> list[str]:
    """*rewrite the command line into the form click reads, keeping what docopt accepted*

    - Options found before or between the command names move to just after the last command name.
    - A unique prefix of a long option of the command (``--over``) is written in full (``--overwrite``).

    **Key Arguments:**

    - ``rootGroup`` -- the top-level click group
    - ``args`` -- the command-line words, without the program name

    **Return:**

    - ``args`` -- the rewritten command-line words

    **Usage:**

    ```python
    normalise_command_line(cli, ["-qV", "reduce", "all", "ws", "--multi"])
    # ["reduce", "all", "-qV", "ws", "--multiprocess"]
    ```
    """
    args = list(args)
    allOptions = _all_options(rootGroup)
    allLongNames = _long_names(allOptions)
    valueOptions = {name for option in allOptions if not option.is_flag for name in option.opts}

    commandPath = []
    leadingOptions = []
    command = rootGroup
    index = 0
    while index < len(args):
        word = args[index]
        if word.startswith("-") and word not in ("-", "--"):
            word = _expand_long_prefix(word, allLongNames)
            leadingOptions.append(word)
            if _takes_a_value(word, valueOptions) and index + 1 < len(args):
                index += 1
                leadingOptions.append(args[index])
            index += 1
            continue
        if not isinstance(command, click.Group) or word not in command.commands:
            break
        commandPath.append(word)
        command = command.commands[word]
        index += 1
        if not isinstance(command, click.Group):
            break

    rest = args[index:]
    endOfOptions = rest.index("--") if "--" in rest else len(rest)
    commandLongNames = _long_names(_all_options(command)) | {"--help"}
    words = leadingOptions + rest[:endOfOptions]
    words = [_expand_long_prefix(word, commandLongNames) for word in words]
    return commandPath + words + rest[endOfOptions:]


def _return_context(**kwargs: object) -> click.Context:
    """*the callback of every leaf command: hand the parsed command back to `parse_command_line`*"""
    return click.get_current_context()


def _flag(shortName: str | None, longName: str, helpText: str) -> Decorator:
    names = (shortName, longName) if shortName else (longName,)
    return click.option(*names, is_flag=True, help=helpText)


def _leaf(name: str, helpText: str, decorators: Sequence[Decorator]) -> click.Command:
    """*build a leaf command that returns its context, with the given option and argument decorators*"""
    callback = _return_context
    for decorator in reversed(decorators):
        callback = decorator(callback)
    return rich_click.command(name, help=helpText, short_help=helpText)(callback)


def _workspace_argument() -> Decorator:
    return click.argument("workspaceDirectory", metavar="[<workspaceDirectory>]", required=False)


def _sof_argument() -> Decorator:
    return click.argument("sofFile", metavar="<sofFile>")


QUIT_ON_FAIL = _flag("-q", "--quitOnFail", "stop the pipeline if a recipe fails")
OVERWRITE = _flag("-x", "--overwrite", "overwrite existing products")
DEBUG = _flag("-d", "--debug", "show debugging plots")
NO_STACK = _flag(None, "--no-stack", "extract each frame or cycle on its own, not stacked (use -x to redo a SOF)")
STARE = _flag(None, "--stare", "reduce nodding frames in stare mode")
OUTPUT = click.option("-o", "--output", metavar="<outputDirectory>", help="the output directory for the recipe product")


def _poly_option(metavar: str) -> Decorator:
    return click.option(
        "--poly",
        metavar=metavar,
        help=(
            "polynomial degrees (overrides parameters found in setting file). oowwss = order_x,order_y,"
            "wavelength_x,wavelength_y,slit_x,slit_y e.g. 345435. od = order,dispersion-axis"
        ),
    )


def _recipe_command(name: str, helpText: str, extraOptions: Sequence[Decorator] = ()) -> click.Command:
    """*build a single-recipe command: `soxspipe <name> <inputFrames> [-Vxd] [-o <outputDirectory>] [-s ...]`*"""
    return _leaf(
        name,
        helpText,
        [
            click.argument("inputFrames", metavar="<inputFrames>"),
            verbose_option,
            OVERWRITE,
            DEBUG,
            OUTPUT,
            settings_option,
            *extraOptions,
        ],
    )


def _session_callback(session_words: tuple[str, ...]) -> click.Context:
    """*check the words after `session`: `ls`, `new`, `new <sessionId>` or `<sessionId>`*"""
    # click PASSES THE ARGUMENT UNDER ITS LOWER-CASE NAME
    sessionWords = session_words
    isValid = len(sessionWords) == 1 or (len(sessionWords) == MAX_SESSION_WORDS and sessionWords[0] == SESSION_NEW_WORD)
    if not isValid:
        raise click.UsageError("Use `session ls`, `session new [<sessionId>]` or `session <sessionId>`.")
    return click.get_current_context()


@rich_click.group(
    cls=ordered_group,
    help=f"Documentation for soxspipe can be found here: {DOCS_URL}",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@version_option(distributionName="soxspipe")
def cli() -> None:
    """the soxspipe command line"""


cli.add_command(
    _leaf(
        "prep",
        "prepare a folder of raw data (workspace) for data reduction",
        [
            _workspace_argument(),
            click.option(
                "--vlt",
                is_flag=True,
                help="only use this flag if setting up a workspace on a VLT environment workstation",
            ),
            _flag("-r", "--refresh", "full refresh, backing up the database and restoring QC history and SOF status"),
        ],
    )
)


@cli.group(cls=ordered_group, help="reduce all of the data in a workspace, or a single science object SOF file")
def reduce() -> None:
    """reduce data"""


reduce.add_command(
    _leaf(
        "all",
        "reduce all of the data in a workspace",
        [
            _workspace_argument(),
            # DOCOPT READ `-b` AS A FLAG FOLLOWED BY A SECOND POSITIONAL ARGUMENT, `<batchSize>`
            click.argument("batchSize", metavar="[<batchSize>]", required=False),
            QUIT_ON_FAIL,
            _flag(
                "-w",
                "--watch",
                "watch the workspace and reduce new raw data as it is added (similar to 'watch' mode but runs in "
                "the foreground)",
            ),
            _flag("-p", "--prep", "prepare a workspace before reducing data"),
            verbose_option,
            _flag(
                "-m",
                "--multiprocess",
                "run reductions of recipe in parallel (experimental, use with caution and check your results "
                "carefully if using this flag)",
            ),
            _flag("-b", "--batch", "reduce data in batches of <batchSize> recipes"),
            click.option(
                "-c", "--cores", metavar="<cores>", help="number of reductions to run in parallel (only with -m)"
            ),
            settings_option,
            NO_STACK,
        ],
    )
)
reduce.add_command(
    _leaf(
        "sof",
        "reduce a single science object SOF file",
        [_sof_argument(), _workspace_argument(), QUIT_ON_FAIL, OVERWRITE, verbose_option, settings_option, NO_STACK],
    )
)

cli.add_command(
    rich_click.command(
        "session",
        help=(
            "manage data-reduction sessions: `session ls` lists them, `session new [<sessionId>]` starts a new one "
            "(A-Z, a-z, 0-9 and/or _; 16 chars max), `session <sessionId>` switches to an existing one"
        ),
        short_help="list, start or switch data-reduction sessions",
    )(
        click.argument("session_words", metavar="(ls|new [<sessionId>]|<sessionId>)", nargs=-1, required=True)(
            _session_callback
        )
    )
)


@cli.group("list", cls=ordered_group, help="list the observations or science object SOF files in a workspace")
def list_group() -> None:
    """list workspace contents"""


list_group.add_command(
    _leaf("ob", "list all observations within the workspace", [_workspace_argument(), settings_option])
)
list_group.add_command(
    _leaf("sof", "list all science object SOF files within the workspace", [_workspace_argument(), settings_option])
)


@cli.group(cls=ordered_group, help="export raw frames")
def raw() -> None:
    """export raw frames"""


raw.add_command(
    _leaf(
        "sof",
        "export all the raw frames needed to reduce a science object SOF file to a directory called `exported` in "
        "the current working directory",
        [_sof_argument(), _workspace_argument(), settings_option],
    )
)

cli.add_command(
    _leaf(
        "check-phase3",
        "check ESO Phase 3 products against the standard; exits 1 if any file fails",
        [click.argument("files", metavar="<file>", nargs=-1, required=True)],
    )
)

for _name, _helpText, _extra in (
    ("mdark", "the master dark recipe", ()),
    ("mbias", "the master bias recipe", ()),
    ("disp_solution", "the disp solution recipe", (_poly_option("<ooww>"),)),
    ("order_centres", "the order centres recipe", (_poly_option("<ooww>"),)),
    ("mflat", "the master flat recipe", ()),
    ("spat_solution", "the spatial solution recipe", (_poly_option("<oowwss>"),)),
    ("stare", "reduce stare mode science frames", (NO_STACK,)),
    ("stare_std", "reduce stare mode standard-star frames", (NO_STACK,)),
    ("nod", "reduce nodding mode science frames", (NO_STACK, STARE)),
    ("nod_std", "reduce nodding mode standard-star frames", (NO_STACK, STARE)),
    ("offset", "reduce offset mode science frames", (NO_STACK,)),
    ("join", "join the UV-VIS and NIR spectra of one observation", ()),
):
    cli.add_command(_recipe_command(_name, _helpText, _extra))


@cli.group(cls=ordered_group, help="start, stop or check the watch daemon")
def watch() -> None:
    """the watch daemon"""


watch.add_command(_leaf("start", "start the watch daemon", [settings_option]))
watch.add_command(_leaf("stop", "stop the watch daemon", [settings_option]))
watch.add_command(_leaf("status", "print the status of the watch daemon", [settings_option]))


def _argument_metavar(argument: click.Argument) -> str:
    """*return the usage text of an argument: its metavar, with `...` when it takes any number of values*"""
    metavar = argument.metavar or f"<{argument.name}>"
    if argument.nargs == -1 and not metavar.startswith("("):
        return f"{metavar}..."
    return metavar


def _synopsis_pieces(command: click.Command) -> str:
    """*return the arguments and options of a command in the docopt usage style: `<sofFile> [-qxV] [-s <x>]`*"""
    pieces = [_argument_metavar(param) for param in command.params if isinstance(param, click.Argument)]
    options = [param for param in command.params if isinstance(param, click.Option)]
    shortFlags = "".join(name[1] for option in options if option.is_flag for name in option.opts if len(name) == 2)
    if shortFlags:
        pieces.append(f"[-{shortFlags}]")
    for option in options:
        shortNames = [name for name in option.opts if len(name) == 2]
        if option.is_flag and not shortNames:
            pieces.append(f"[{option.opts[0]}]")
        elif not option.is_flag:
            name, separator = (shortNames[0], " ") if shortNames else (option.opts[0], "=")
            pieces.append(f"[{name}{separator}{option.metavar}]")
    return " ".join(pieces)


def command_forms(command: click.Command | None = None, path: tuple[str, ...] = ()) -> list[str]:
    """*return one usage line for every command, in the docopt style of the old help*

    Commands of the same group with the same arguments and options share one line: `soxspipe watch
    (start|stop|status) [-s <pathToSettingsFile>]`.

    **Key Arguments:**

    - ``command`` -- the command to start from. Default: the top-level group.
    - ``path`` -- the command names that lead to ``command``

    **Return:**

    - ``forms`` -- the usage lines, without a leading program name

    **Usage:**

    ```python
    command_forms()[0]  # "prep [<workspaceDirectory>] [-r] [--vlt]"
    ```
    """
    command = command if command is not None else cli
    if not isinstance(command, click.Group):
        return [" ".join([*path, _synopsis_pieces(command)]).strip()]

    forms = []
    subcommands = [command.commands[name] for name in command.list_commands(None)]
    leaves = [sub for sub in subcommands if not isinstance(sub, click.Group)]
    leafPieces = {_synopsis_pieces(leaf) for leaf in leaves}
    if path and len(leaves) > 1 and len(leafPieces) == 1 and len(leaves) == len(subcommands):
        names = "|".join(leaf.name for leaf in leaves)
        return [" ".join([*path, f"({names})", leafPieces.pop()]).strip()]
    for subcommand in subcommands:
        forms += command_forms(subcommand, (*path, subcommand.name))
    return forms


# THE TOP-LEVEL HELP LISTS EVERY COMMAND FORM, AS THE DOCOPT USAGE BLOCK DID. `\b` KEEPS THE LINE BREAKS
cli.help = f"Documentation for soxspipe can be found here: {DOCS_URL}\n\n\b\nUsage forms:\n" + "\n".join(
    f"  soxspipe {form}" for form in ["--version", *command_forms()]
)


def _legacy_arguments(arguments: dict[str, object]) -> dict[str, object]:
    """*turn the click arguments dictionary into the exact dictionary docopt gave for the old usage block*

    **Key Arguments:**

    - ``arguments`` -- the dictionary from `fundamentals.click_tools.arguments_from_context`

    **Return:**

    - ``arguments`` -- a new dictionary with the docopt keys and values
    """
    arguments = dict(arguments)

    # `--version` EXITS DURING PARSING, SO IT IS NEVER SET HERE
    arguments["--version"] = False

    sessionWords = arguments.pop("<session_words>", [])
    isNew = bool(sessionWords) and sessionWords[0] == SESSION_NEW_WORD
    arguments["ls"] = sessionWords == [SESSION_LIST_WORD]
    arguments["new"] = isNew
    if isNew:
        arguments["<sessionId>"] = sessionWords[1] if len(sessionWords) == MAX_SESSION_WORDS else None
    elif len(sessionWords) == 1 and not arguments["ls"]:
        arguments["<sessionId>"] = sessionWords[0]
    else:
        arguments["<sessionId>"] = None

    return arguments


def parse_command_line(argv: Sequence[str]) -> dict[str, object]:
    """*parse the soxspipe command line into the docopt-style arguments dictionary*

    Help and version requests print their text and exit with status 0. A command line that is not valid prints
    the error and exits with status 1, as docopt did.

    **Key Arguments:**

    - ``argv`` -- the command-line words, without the program name

    **Return:**

    - ``arguments`` -- the arguments dictionary, with the same keys and values docopt gave

    **Usage:**

    ```python
    from soxspipe.cl_parser import parse_command_line

    arguments = parse_command_line(["reduce", "all", "-q"])
    arguments["--quitOnFail"]  # True
    ```
    """
    configure_rich_click()
    try:
        result = cli.main(args=list(argv), prog_name="soxspipe", standalone_mode=False)
    except click.exceptions.ClickException as error:
        error.show()
        raise SystemExit(1) from error
    except click.exceptions.Abort as error:
        raise SystemExit(1) from error
    except SystemExit as error:
        # rich-click EXITS ON ITS OWN WHEN A GROUP IS NAMED WITHOUT A COMMAND; AS WITH DOCOPT, A FAILURE EXITS WITH 1
        if error.code in (0, None):
            raise
        raise SystemExit(1) from error
    if not isinstance(result, click.Context):
        # HELP, VERSION, OR A GROUP NAMED WITHOUT ITS COMMAND (WHICH PRINTS ITS HELP): click RETURNS THE EXIT
        # STATUS INSTEAD OF A CONTEXT. AS WITH DOCOPT, EVERY FAILURE EXITS WITH STATUS 1
        raise SystemExit(1 if result else 0)
    return _legacy_arguments(arguments_from_context(result))


def command_paths(command: click.Command | None = None, path: tuple[str, ...] = ()) -> list[tuple[str, ...]]:
    """*return the command-name path of every command, groups first, in the order `soxspipe --help` lists them*

    **Key Arguments:**

    - ``command`` -- the command to start from. Default: the top-level group.
    - ``path`` -- the command names that lead to ``command``

    **Return:**

    - ``paths`` -- a list of tuples of command names; the top-level group is the empty tuple

    **Usage:**

    ```python
    command_paths()[:3]  # [(), ("prep",), ("reduce",)]
    ```
    """
    command = command if command is not None else cli
    paths = [tuple(path)]
    if isinstance(command, click.Group):
        for name in command.list_commands(None):
            paths += command_paths(command.commands[name], (*path, name))
    return paths


def help_text(path: Sequence[str] = ()) -> str:
    """*return the plain help text of a command, as `soxspipe <path> --help` prints it, without colour*

    **Key Arguments:**

    - ``path`` -- the command names, for example ``("reduce", "all")``. Default: the top-level help.

    **Return:**

    - ``text`` -- the help text

    **Usage:**

    ```python
    print(help_text(("reduce", "all")))
    ```
    """
    from click.testing import CliRunner

    result = CliRunner().invoke(
        cli,
        [*path, "--help"],
        prog_name="soxspipe",
        env={"NO_COLOR": "1", "COLUMNS": str(HELP_PAGE_WIDTH), "TERM": "dumb"},
        terminal_width=HELP_PAGE_WIDTH,
    )
    if result.exit_code != 0:
        raise RuntimeError(f"`soxspipe {' '.join(path)} --help` failed: {result.output}")
    return "\n".join(line.rstrip() for line in result.output.splitlines()).strip("\n") + "\n"
