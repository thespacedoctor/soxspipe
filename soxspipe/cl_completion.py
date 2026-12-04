"""
*Dynamic values for soxspipe shell completion: session IDs, SOF files and folders (DY-2614)*

The shell calls soxspipe on every press of the tab key, so these functions must be fast and quiet. They read
only folder listings: they never open the workspace database, write a file or a log, or print anything.
"""

from pathlib import Path

import click
from click.shell_completion import CompletionItem

SOF_SUFFIX = ".sof"
SESSIONS_FOLDER = "sessions"
SESSION_ID_FILE = ".sessionid"
SESSION_KEYWORDS = ("ls", "new")


def complete_directory(ctx: click.Context, param: click.Parameter, incomplete: str) -> list[CompletionItem]:
    """*let the shell complete folder names*"""
    return [CompletionItem(incomplete, type="dir")]


def complete_frames(ctx: click.Context, param: click.Parameter, incomplete: str) -> list[CompletionItem]:
    """*offer the SOF files that start with ``incomplete``, and let the shell complete folder names*

    A folder is offered as well because a recipe's `<inputFrames>` can be a folder of frames.
    """
    folder, separator, prefix = incomplete.rpartition("/")
    searchFolder = Path(folder or separator or ".")
    try:
        names = sorted(
            entry.name
            for entry in searchFolder.iterdir()
            if entry.name.startswith(prefix) and entry.name.endswith(SOF_SUFFIX) and entry.is_file()
        )
    except OSError:
        names = []
    sofFiles = [CompletionItem(f"{folder}{separator}{name}") for name in names]
    return [*sofFiles, CompletionItem(incomplete, type="dir")]


def session_ids(workspace: Path = Path()) -> list[str]:
    """*return the session IDs of the workspace in ``workspace``, or an empty list when it is not a workspace*

    A workspace has a `sessions` folder that holds a `.sessionid` file and one folder for each session.
    """
    sessionsFolder = workspace / SESSIONS_FOLDER
    if not (sessionsFolder / SESSION_ID_FILE).is_file():
        return []
    try:
        return sorted(
            entry.name for entry in sessionsFolder.iterdir() if entry.is_dir() and not entry.name.startswith(".")
        )
    except OSError:
        return []


def complete_session_words(ctx: click.Context, param: click.Parameter, incomplete: str) -> list[CompletionItem]:
    """*complete the first word after `session`: `ls`, `new`, or a session ID of the workspace in the current folder*

    Nothing is offered after `session new`, because the new session ID is a new name.
    """
    if ctx.params.get(param.name):
        return []
    words = [*SESSION_KEYWORDS, *session_ids()]
    return [CompletionItem(word) for word in words if word.startswith(incomplete)]
