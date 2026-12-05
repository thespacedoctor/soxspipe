"""Fixtures shared by the unit tests."""

from __future__ import annotations

from collections.abc import Iterator

import pytest

from soxspipe.commonutils import yaml_loader


@pytest.fixture
def fresh_cache() -> Iterator[None]:
    """Empty the packaged-YAML cache before and after a test that counts or edits cached parses."""
    yaml_loader.clear_packaged_yaml_cache()
    yield
    yaml_loader.clear_packaged_yaml_cache()
