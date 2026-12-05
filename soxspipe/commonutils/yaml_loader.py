"""
*Parse YAML with libyaml when it is available, and cache the YAML files that ship inside the package*

Each call site imports this module inside its own function.
It is deliberately absent from ``soxspipe/commonutils/__init__.py``, where the import order is load-bearing.

**Usage:**

```python
from soxspipe.commonutils.yaml_loader import load_packaged_yaml, load_yaml_file

# A FILE THAT SHIPS INSIDE THE PACKAGE: NORMALLY PARSED ONCE PER PROCESS, A DEEP COPY EACH CALL
defaults = load_packaged_yaml(defaultsPath)

# A FILE THE USER CAN EDIT: READ AGAIN ON EVERY CALL
settings = load_yaml_file("soxspipe.yaml")
```
"""

import copy
import functools
import os
import types
from pathlib import Path
from typing import IO, Any

import yaml


def _safe_loader_class(yamlModule: types.ModuleType = yaml) -> type:
    """*return the fastest safe YAML loader the module offers*

    **Key Arguments:**

    - ``yamlModule`` -- the module to take the loader from. Default *yaml*

    **Return:**

    - ``CSafeLoader`` when libyaml is available, otherwise ``SafeLoader``
    """
    return getattr(yamlModule, "CSafeLoader", yamlModule.SafeLoader)


SAFE_LOADER = _safe_loader_class()


def safe_load(stream: str | bytes | IO[str]) -> Any:
    """*parse a YAML string or stream with the safe loader*

    **Key Arguments:**

    - ``stream`` -- a YAML string or an open text stream

    **Return:**

    - the parsed content. Python object tags are refused
    """
    return yaml.load(stream, Loader=SAFE_LOADER)  # noqa: S506


def load_yaml_file(path: str | os.PathLike[str]) -> Any:
    """*parse a YAML file, reading it again on every call*

    Use this for any file a user can edit, such as a workspace ``soxspipe.yaml``.

    **Key Arguments:**

    - ``path`` -- the path to the YAML file

    **Return:**

    - the parsed content
    """
    with open(path, encoding="utf-8") as stream:
        return safe_load(stream)


@functools.cache
def _parse_packaged_yaml(resolvedPath: str) -> Any:
    """*parse a packaged YAML file, normally once per resolved path*"""
    return load_yaml_file(resolvedPath)


def load_packaged_yaml(path: str | os.PathLike[str]) -> Any:
    """*read a YAML file that ships inside the package, normally parsing it once per process*

    Two threads that call this for the same new path at the same moment can both parse it.
    That is harmless, because every caller gets a deep copy.

    Never use this for a file a user can edit. The result is a deep copy.
    A caller can change it without changing what the next caller gets.

    **Key Arguments:**

    - ``path`` -- the path to the packaged YAML file

    **Return:**

    - an independent copy of the parsed content
    """
    return copy.deepcopy(_parse_packaged_yaml(str(Path(path).resolve())))


def clear_packaged_yaml_cache() -> None:
    """*forget every parsed packaged YAML file*"""
    _parse_packaged_yaml.cache_clear()
