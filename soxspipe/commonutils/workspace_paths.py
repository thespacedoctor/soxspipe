#!/usr/bin/env python
"""
*Join a path under a workspace root*

``data_organiser``, ``set_of_files`` and ``toolkit`` all hold workspace-relative paths such as
``./raw/2024-01-01/a.fits``. This module gives them one rule for turning such a path into a path that does not
depend on the current working directory.

This module imports nothing from soxspipe, so any module can import it without creating an import cycle.

Author
: David Young

Date Created
: November 18, 2026
"""

import os
from collections.abc import Iterable
from pathlib import Path

CURRENT_DIRECTORY_ROOTS = (".", "./", "")
REDUCED_PREFIX = "./reduced"


def path_under_root(path: str, rootDir: str) -> str:
    """*return a path joined under the workspace root*

    **Key Arguments:**

    - ``path`` -- a file path, normally relative to the workspace
    - ``rootDir`` -- the workspace root. A leading ``~`` is expanded. ``"."``, ``"./"`` and ``""`` mean the current
      working directory

    **Return:**

    - ``rootedPath`` -- ``path`` unchanged when it is absolute or ``rootDir`` is the current working directory,
      else the tidied ``path`` joined to ``rootDir``

    **Usage:**

    ```python
    from soxspipe.commonutils.workspace_paths import path_under_root
    path_under_root("./raw/2024-01-01/a.fits", "/data/workspace")
    # "/data/workspace/raw/2024-01-01/a.fits"
    ```
    """
    if rootDir in CURRENT_DIRECTORY_ROOTS or os.path.isabs(path):
        return path
    return os.path.normpath(os.path.join(os.path.expanduser(rootDir), path))


def expand_workspace_root(rootDir: str) -> str:
    """*return the workspace root with a leading ``~`` or ``~user`` expanded to the home directory*

    A ``~`` anywhere else in the root is part of the name and stays. The recipes build the directories they write to
    from the ``workspace-root-dir`` setting this way, so anything that predicts where a recipe writes must expand the
    root the same way.

    **Key Arguments:**

    - ``rootDir`` -- the ``workspace-root-dir`` setting, or the ``-o`` output directory that replaces it

    **Return:**

    - ``expandedRoot`` -- ``rootDir`` with the home directory in place of a leading ``~``

    **Usage:**

    ```python
    from soxspipe.commonutils.workspace_paths import expand_workspace_root
    expand_workspace_root("~/workspace")
    # "/Users/me/workspace"
    expand_workspace_root("/data/a~b")
    # "/data/a~b"
    ```
    """
    return os.path.expanduser(rootDir)


def session_reduced_path(path: str, session: str | None) -> str:
    """*move a leading ``./reduced`` folder of a workspace path under the session*

    Only the start of the path is changed, and only when ``./reduced`` is the whole first folder, so ``./reduced_old``
    and an absolute path that holds ``./reduced`` stay as they are.

    **Key Arguments:**

    - ``path`` -- a workspace path, such as ``./reduced/2024-01-01/a.fits``
    - ``session`` -- the name of the session, or *None* for no change

    **Return:**

    - ``sessionPath`` -- ``./sessions/<session>/reduced/...``, or ``path`` unchanged

    **Usage:**

    ```python
    from soxspipe.commonutils.workspace_paths import session_reduced_path
    session_reduced_path("./reduced/2024-01-01/a.fits", "base")
    # "./sessions/base/reduced/2024-01-01/a.fits"
    ```
    """
    rest = path[len(REDUCED_PREFIX) :]
    if not session or not path.startswith(REDUCED_PREFIX) or (rest and not rest.startswith("/")):
        return path
    return f"./sessions/{session}/reduced{rest}"


def path_within(path: str | os.PathLike[str], owners: Iterable[str | os.PathLike[str]]) -> Path | None:
    """*resolve a path, symbolic links included, and return it only when it lies under one of the owner folders*

    **Key Arguments:**

    - ``path`` -- the path to check. It need not exist
    - ``owners`` -- the folders the path must lie under

    **Return:**

    - ``resolved`` -- the resolved path, or *None* when it lies under none of the owners or cannot be resolved

    **Usage:**

    ```python
    resolved = path_within(path, [Path(root) / "reduced"])
    ```
    """
    try:
        resolved = Path(path).resolve()
        for owner in owners:
            if resolved.is_relative_to(Path(owner).resolve()):
                return resolved
    except (OSError, RuntimeError):
        return None
    return None
