"""
*The soxspipe command line, built with click and rich-click*

`parse_command_line` turns the command-line words into the docopt-style arguments dictionary that `cl_utils.main`
has always used (`--settings`, `<inputFrames>`, `reduce`, ...), so the command handlers did not change when the
command line moved from docopt to click (DY-2612).

The help is tiered (DY-2613): `soxspipe --help` shows the common commands, `soxspipe --help-all` shows every command
in groups, and each command's help has grouped options, examples and a docs link. The help content lives in
`cl_help`.
"""

from collections.abc import Callable, Sequence

import click
import rich_click
from fundamentals.click_tools import (
    arguments_from_context,
    completion_command,
    configure_rich_click,
    settings_option,
    verbose_option,
    version_option,
)
from rich_click.rich_panel import RichCommandPanel, RichOptionPanel

from soxspipe import cl_help
from soxspipe.cl_completion import complete_directory, complete_frames, complete_session_words

# THE WORDS `session` TAKES BEFORE A SESSION ID
SESSION_LIST_WORD = "ls"
SESSION_NEW_WORD = "new"
MAX_SESSION_WORDS = 2

# THE WIDTH OF THE HELP TEXT IN THE DOCS USAGE PAGE
HELP_PAGE_WIDTH = 100

# A CLICK DECORATOR THAT ADDS AN OPTION OR ARGUMENT TO A COMMAND
Decorator = Callable[[Callable], Callable]

# THE KEY IN `ctx.meta` THAT SAYS WHICH TIER OF THE TOP-LEVEL HELP IS BEING SHOWN
HELP_TIER_KEY = "soxspipe.helpTier"
FIRST_GLANCE_TIER = "first glance"
HELP_ALL_TIER = "all"


class _docs_epilog:
    """*a mixin that ends a command's help with the link to its docs page*

    The link is made each time the help is shown, so it is clickable on a terminal and a plain URL in a pipe. It
    is added after rich-click has laid out the help, so a long URL is never wrapped. `docsPath` holds the command
    names of the command; `_attach_help` sets it.
    """

    docsPath: tuple[str, ...] = ()

    def get_help(self, ctx: click.Context) -> str:
        return f"{super().get_help(ctx).rstrip()}\n\n {cl_help.docs_epilog(self.docsPath)}\n"


class soxspipe_command(_docs_epilog, rich_click.RichCommand):
    """*a leaf command whose help ends with its docs link*"""


class ordered_group(_docs_epilog, rich_click.RichGroup):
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
    # THE HELP OPTION IS NOT A PARAMETER, SO ADD IT BY NAME: `--help` MUST NOT BE READ AS A PREFIX OF `--help-all`
    allLongNames = _long_names(allOptions) | {"--help"}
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
    return rich_click.command(name, cls=soxspipe_command, help=helpText, short_help=helpText)(callback)


def _workspace_argument() -> Decorator:
    return click.argument(
        "workspaceDirectory", metavar="[<workspaceDirectory>]", required=False, shell_complete=complete_directory
    )


def _sof_argument() -> Decorator:
    return click.argument("sofFile", metavar="<sofFile>", shell_complete=complete_frames)


QUIT_ON_FAIL = _flag("-q", "--quitOnFail", "stop the pipeline if a recipe fails")
OVERWRITE = _flag("-x", "--overwrite", "overwrite existing products")
DEBUG = _flag("-d", "--debug", "show debugging plots")
NO_STACK = _flag(None, "--no-stack", "extract each frame or cycle on its own, not stacked (use -x to redo a SOF)")
STARE = _flag(None, "--stare", "reduce nodding frames in stare mode")
SHOW_PLOTS = _flag(
    None,
    "--showplots",
    "show each QC plot in a window as it is saved; the run waits until you close it (serial runs only)",
)
NO_PLOTS = _flag(
    None,
    "--noplots",
    "write no QC plots and list none as products, for a faster run (overrides the `qc-plots` setting)",
)
NOPLOTS_WITH_SHOWPLOTS_MESSAGE = (
    "--noplots and --showplots cannot be used together: --noplots saves no QC plot to show."
)
SHOWPLOTS_SERIAL_MESSAGE = (
    "--showplots needs a serial run: it cannot be used with -m/--multiprocess, -w/--watch or the watch daemon."
)
OUTPUT = click.option(
    "-o",
    "--output",
    metavar="<outputDirectory>",
    shell_complete=complete_directory,
    help="the output directory for the recipe product",
)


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
            click.argument("inputFrames", metavar="<inputFrames>", shell_complete=complete_frames),
            verbose_option,
            OVERWRITE,
            DEBUG,
            OUTPUT,
            settings_option,
            *extraOptions,
            SHOW_PLOTS,
            NO_PLOTS,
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


class root_group(ordered_group):
    """*the top-level group: its help shows the common commands, or with `--help-all` every command in groups*"""

    @property
    def help(self) -> str:
        return _top_level_help(_help_tier())

    @help.setter
    def help(self, value: str | None) -> None:
        # THE TOP-LEVEL HELP IS BUILT FOR THE TIER BEING SHOWN
        pass

    @property
    def panels(self) -> list[RichCommandPanel]:
        if _help_tier() != HELP_ALL_TIER:
            return []
        return [RichCommandPanel(name, commands=list(names)) for name, names in cl_help.HELP_ALL_GROUPS.items()]

    @panels.setter
    def panels(self, value: list) -> None:
        # THE PANELS DEPEND ON THE TIER BEING SHOWN
        pass

    def list_commands(self, ctx: click.Context | None) -> list[str]:
        names = super().list_commands(ctx)
        if _help_tier() == FIRST_GLANCE_TIER:
            return [name for name in names if name in cl_help.FIRST_GLANCE_COMMANDS]
        return names

    def get_help(self, ctx: click.Context) -> str:
        isTierSet = HELP_TIER_KEY in ctx.meta
        ctx.meta.setdefault(HELP_TIER_KEY, FIRST_GLANCE_TIER)
        try:
            return super().get_help(ctx)
        finally:
            if not isTierSet:
                del ctx.meta[HELP_TIER_KEY]


def _help_tier() -> str | None:
    """*return the tier of the top-level help being shown, or None when no help is being shown*"""
    ctx = click.get_current_context(silent=True)
    return ctx.meta.get(HELP_TIER_KEY) if ctx is not None else None


def _show_every_command(ctx: click.Context, param: click.Parameter, value: bool) -> None:
    """*the `--help-all` callback: print the help with every command, in groups, and exit*"""
    if not value or ctx.resilient_parsing:
        return
    ctx.meta[HELP_TIER_KEY] = HELP_ALL_TIER
    click.echo(ctx.get_help(), color=ctx.color)
    ctx.exit()


@rich_click.group(cls=root_group, context_settings={"help_option_names": ["-h", "--help"]})
@version_option(distributionName="soxspipe")
@click.option(
    "--help-all",
    is_flag=True,
    is_eager=True,
    expose_value=False,
    callback=_show_every_command,
    help="Show every command, in groups, and exit.",
)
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
                "run the reductions of each recipe in parallel (set the number of workers with -c)",
            ),
            _flag("-b", "--batch", "reduce data in batches of <batchSize> recipes"),
            click.option(
                "-c", "--cores", metavar="<cores>", help="number of reductions to run in parallel (only with -m)"
            ),
            settings_option,
            NO_STACK,
            SHOW_PLOTS,
            NO_PLOTS,
        ],
    )
)
reduce.add_command(
    _leaf(
        "sof",
        "reduce a single science object SOF file",
        [
            _sof_argument(),
            _workspace_argument(),
            QUIT_ON_FAIL,
            OVERWRITE,
            verbose_option,
            settings_option,
            NO_STACK,
            SHOW_PLOTS,
            NO_PLOTS,
        ],
    )
)

cli.add_command(
    rich_click.command(
        "session",
        cls=soxspipe_command,
        help=(
            "manage data-reduction sessions: `session ls` lists them, `session new [<sessionId>]` starts a new one "
            "(A-Z, a-z, 0-9 and/or _; 16 chars max), `session <sessionId>` switches to an existing one"
        ),
        short_help="list, start or switch data-reduction sessions",
    )(
        click.argument(
            "session_words",
            metavar="(ls|new [<sessionId>]|<sessionId>)",
            nargs=-1,
            required=True,
            shell_complete=complete_session_words,
        )(_session_callback)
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

cli.add_command(
    _leaf(
        "docs",
        "open the soxspipe docs, or the docs page of a command, in the default browser",
        [click.argument("command_words", metavar="[<command>...]", nargs=-1)],
    )
)
cli.add_command(completion_command(progName="soxspipe", cls=soxspipe_command))


def _argument_metavar(argument: click.Argument) -> str:
    """*return the usage text of an argument: its metavar, with `...` when it takes any number of values*"""
    metavar = argument.metavar or f"<{argument.name}>"
    if argument.nargs == -1 and not metavar.startswith("(") and "..." not in metavar:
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


def _top_level_help(tier: str | None) -> str:
    """*return the top-level help text: the usage forms of the common commands, or with `--help-all` of every
    command, then examples*"""
    forms = ["--version", *command_forms()]
    if tier != HELP_ALL_TIER:
        forms = [form for form in forms if form.split()[0] in cl_help.FIRST_GLANCE_COMMANDS]
    usageForms = "\n".join(f"  soxspipe {form}" for form in forms)
    helpText = (
        "soxspipe reduces raw SOXS data to calibrated spectra.\n\n"
        f"\b\nUsage forms:\n{usageForms}\n\n{cl_help.examples_text(())}"
    )
    if tier == HELP_ALL_TIER:
        return helpText
    return (
        f"{helpText}\n\nRun `soxspipe --help-all` to see every command, or `soxspipe <command> --help` for the help "
        "of one command."
    )


def _option_panels(command: click.Command) -> list[RichOptionPanel]:
    """*return the help groups of a leaf command: its arguments, its common options and its advanced options*"""
    arguments = [param.name for param in command.params if isinstance(param, click.Argument)]
    options = [param.opts[-1] for param in command.params if isinstance(param, click.Option)]
    common = [name for name in options if name not in cl_help.ADVANCED_OPTIONS]
    advanced = [name for name in options if name in cl_help.ADVANCED_OPTIONS]
    panels = [RichOptionPanel("Arguments", options=arguments)] if arguments else []
    panels.append(RichOptionPanel("Common options", options=[*common, "--help"]))
    if advanced:
        panels.append(RichOptionPanel("Advanced options", options=advanced))
    return panels


def _attach_help(command: click.Command, path: tuple[str, ...] = ()) -> None:
    """*give every command below ``command`` its examples, its docs link and, for a leaf, its option groups*

    This runs once, while the command line is built.
    """
    command.docsPath = path
    if path:
        summary = command.help
        command.short_help = command.short_help or summary
        command.help = f"{summary}\n\n{cl_help.examples_text(path)}"
    if not isinstance(command, click.Group):
        for panel in _option_panels(command):
            command.add_panel(panel)
        return
    for name, subcommand in command.commands.items():
        _attach_help(subcommand, (*path, name))


_attach_help(cli)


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
    if "--showplots" in argv and normalise_command_line(cli, argv)[:1] == ["watch"]:
        # THE WATCH COMMANDS HAVE NO `--showplots`; SAY WHY, RATHER THAN CALL IT AN UNKNOWN OPTION
        _refuse_showplots()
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
    arguments = _legacy_arguments(arguments_from_context(result))
    if arguments["--showplots"] and (arguments["--multiprocess"] or arguments["--watch"]):
        _refuse_showplots()
    if arguments["--showplots"] and arguments["--noplots"]:
        _refuse_showplots(NOPLOTS_WITH_SHOWPLOTS_MESSAGE)
    return arguments


def _refuse_showplots(message: str = SHOWPLOTS_SERIAL_MESSAGE) -> None:
    """*print why `--showplots` cannot be used in this run, and exit with status 1*"""
    click.echo(f"Error: {message}", err=True)
    raise SystemExit(1)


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
        [*path, "--help"] if path else ["--help-all"],
        prog_name="soxspipe",
        env={"NO_COLOR": "1", "COLUMNS": str(HELP_PAGE_WIDTH), "TERM": "dumb"},
        terminal_width=HELP_PAGE_WIDTH,
    )
    if result.exit_code != 0:
        raise RuntimeError(f"`soxspipe {' '.join(path)} --help` failed: {result.output}")
    return "\n".join(line.rstrip() for line in result.output.splitlines()).strip("\n") + "\n"
