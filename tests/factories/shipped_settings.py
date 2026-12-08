"""Cached loader for the settings files that ship in the package (DY-2639)."""

from __future__ import annotations

import copy
import functools
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import yaml

import soxspipe

PACKAGE_DIR = Path(soxspipe.__file__).parent
SHIPPED_SETTINGS_FILES = (
    "soxs_default_settings.yaml",
    "xsh_default_settings.yaml",
    "test_settings_soxs.yaml",
    "test_settings_soxs_sim.yaml",
    "test_settings_xsh.yaml",
)
SAFE_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


@functools.cache
def _parse_shipped_settings(fileName: str) -> dict[str, Any]:
    """Parse one shipped settings file, once per process."""
    return yaml.load((PACKAGE_DIR / fileName).read_text(), Loader=SAFE_LOADER)  # noqa: S506


def shipped_settings(fileName: str = "soxs_default_settings.yaml") -> dict[str, Any]:
    """Return an independent copy of a settings file that ships in the package.

    The file is parsed once per process. Every call returns a deep copy, so a test can change the result freely.
    Only the tracked settings files in the package folder are accepted, because a file that a test writes
    must never be cached.
    """
    if fileName not in SHIPPED_SETTINGS_FILES:
        raise ValueError(f"{fileName} is not a shipped settings file ({', '.join(SHIPPED_SETTINGS_FILES)})")
    return copy.deepcopy(_parse_shipped_settings(fileName))


def flatten(node: Any, path: tuple[str, ...] = ()) -> dict[tuple[str, ...], Any]:
    """Return every leaf of a nested mapping, keyed by its path. An empty mapping is a leaf."""
    if not isinstance(node, Mapping) or not node:
        return {path: node}
    leaves: dict[tuple[str, ...], Any] = {}
    for key, value in node.items():
        leaves.update(flatten(value, (*path, str(key))))
    return leaves
