"""*tests for the README that `soxspipe prep` writes into the reduced-products folder (DY-1329)*"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import soxspipe

pytestmark = pytest.mark.unit

README = Path(soxspipe.__file__).parent / "resources" / "reduced_readme.md"
DOCS_ROOT = Path(soxspipe.__file__).parent.parent / "docs" / "source"
DOCS_URL = "https://soxspipe.readthedocs.io/en/main/"
LINK = re.compile(r"\]\((https://[^)\s]+)\)")


def _links() -> list[str]:
    return LINK.findall(README.read_text())


def test_the_readme_resource_links_to_the_readthedocs_pages() -> None:
    # ACT
    links = _links()

    # ASSERT
    assert links
    assert all(link.startswith(DOCS_URL) and link.endswith(".html") for link in links)


def test_every_link_of_the_readme_names_a_page_of_the_documentation_source() -> None:
    # ARRANGE
    pages = [link.removeprefix(DOCS_URL).removesuffix(".html") for link in _links()]

    # ACT
    missing = [page for page in pages if not (DOCS_ROOT / f"{page}.md").is_file()]

    # ASSERT
    assert missing == []


def test_the_readme_links_to_the_page_of_every_recipe_that_writes_products() -> None:
    # ARRANGE
    recipes = sorted(path.stem for path in (DOCS_ROOT / "recipes").glob("soxs_*.md"))

    # ACT
    unlinked = [recipe for recipe in recipes if f"{DOCS_URL}recipes/{recipe}.html" not in _links()]

    # ASSERT
    assert unlinked == []


def test_the_readme_resource_starts_by_saying_that_prep_overwrites_edits() -> None:
    # ACT
    firstLine = README.read_text().splitlines()[0]

    # ASSERT
    assert "overwrite" in firstLine or "replaces" in firstLine
