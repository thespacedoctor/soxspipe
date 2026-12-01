"""The md5 sum that the preview writer and the Phase 3 checker both use for a linked file (DY-2363)."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from soxspipe.commonutils.file_checksum import MD5_CHUNK_BYTES, md5_of_file

pytestmark = pytest.mark.unit


def test_the_md5_of_a_small_file_is_its_hex_digest(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "small.png"
    path.write_bytes(b"a small file")

    # ACT
    md5 = md5_of_file(path)

    # ASSERT
    assert md5 == hashlib.md5(b"a small file", usedforsecurity=False).hexdigest()


def test_the_md5_of_a_file_larger_than_one_chunk_covers_every_chunk(tmp_path: Path) -> None:
    # ARRANGE
    content = bytes(range(256)) * (2 * MD5_CHUNK_BYTES // 256 + 3)
    path = tmp_path / "large.png"
    path.write_bytes(content)

    # ACT
    md5 = md5_of_file(path)

    # ASSERT
    assert len(content) > 2 * MD5_CHUNK_BYTES
    assert md5 == hashlib.md5(content, usedforsecurity=False).hexdigest()


def test_the_md5_of_a_missing_file_raises(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "missing.png"

    # ACT AND ASSERT
    with pytest.raises(FileNotFoundError):
        md5_of_file(path)
