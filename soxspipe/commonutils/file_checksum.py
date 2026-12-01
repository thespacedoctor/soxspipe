#!/usr/bin/env python
"""
*The md5 sum of a file, for the* ``ASSOM`` *card of a Phase 3 product and the check that reads it back*

The writer of an ancillary file and the Phase 3 checker both call ``md5_of_file``, so the sum a product records and the
sum the checker expects cannot be computed in two different ways. This module imports nothing from the package, so any
module can import it without a cycle.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from pathlib import Path

# THE SIZE OF THE PIECES A FILE IS READ IN, SO A LARGE FILE IS NEVER HELD IN MEMORY
MD5_CHUNK_BYTES = 1024 * 1024


def md5_of_file(path: Path | str) -> str:
    """*return the md5 sum of a file as a 32-character hexadecimal string*

    **Key Arguments:**

    - ``path`` -- the path of the file

    **Return:**

    - ``md5`` -- the hexadecimal md5 sum of the file content

    **Raises:**

    - ``FileNotFoundError`` -- if the file does not exist

    **Usage:**

    ```python
    md5 = md5_of_file("SOXS_20260112T012345_STARE_ph3_preview.png")
    ```
    """
    import hashlib

    digest = hashlib.md5(usedforsecurity=False)
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(MD5_CHUNK_BYTES), b""):
            digest.update(chunk)
    return digest.hexdigest()
