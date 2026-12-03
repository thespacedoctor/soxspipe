"""Phase 3 product checks shared by the real-data acceptance checks (DY-2375)."""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from soxspipe.commonutils.join_spectra import NIR_ARM, VIS_ARM
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.spectrum_names import (
    FAILED_SUFFIX,
    OBSERVING_MODES,
    PHASE3_PRODUCT_PREFIX,
    PHASE3_STEM_SUFFIX,
)

# `SOXS_[<ARM>_]<YYYYMMDDTHHMMSS>_<MODE>_ph3[_FAILED].fits`: A JOINED PRODUCT HAS NO ARM FIELD
_PRODUCT_NAME_PATTERN = re.compile(
    rf"{PHASE3_PRODUCT_PREFIX}_(?:(?P<arm>{VIS_ARM}|{NIR_ARM})_)?(?P<stamp>\d{{8}}T\d{{6}})"
    rf"_(?P<mode>{'|'.join(OBSERVING_MODES)}){PHASE3_STEM_SUFFIX}(?P<failed>{FAILED_SUFFIX})?\.fits"
)

# THE OBSERVING MODES OF THE GATE'S PRODUCTS (THE PRODUCTION CODE HOLDS ONLY THE TUPLE OF ALL MODES)
STARE_MODE = "STARE"
OFFSET_MODE = "OFFSET"

# THE STARE PAIR OF THE GATE: THE TWO ARMS OF ONE TEMPLATE RUN OF CD-32 5613 (OBS ID 1000609316)
STARE_VIS_SOF = "20260124T080811_VIS_1X1_1_STARE_OBJ_SLIT5_0_300_0S_SOXS_CD-325613.sof"
STARE_NIR_SOF = "20260124T080809_NIR_3_STARE_OBJ_SLIT5_0_150_0S_SOXS_CD-325613.sof"
STARE_TPL_START = "2026-01-24T08:07:48"


@dataclass(frozen=True)
class ExpectedProduct:
    """One Phase 3 product that the gate's reduction must write: the arms it holds and its observing mode."""

    arms: tuple[str, ...]
    mode: str


@dataclass(frozen=True)
class ProductName:
    """The fields of a Phase 3 product file name."""

    arms: tuple[str, ...]
    stamp: str
    mode: str
    isFailed: bool


def parse_product_name(name: str) -> ProductName | None:
    """Return the fields of a Phase 3 product file name, or None for any other file.

    A joined product has no arm field in its name, so it names both arms.
    """
    match = _PRODUCT_NAME_PATTERN.fullmatch(name)
    if match is None:
        return None
    arms = (match["arm"],) if match["arm"] else (VIS_ARM, NIR_ARM)
    return ProductName(arms=arms, stamp=match["stamp"], mode=match["mode"], isFailed=match["failed"] is not None)


def _parse_products(workspacePath: Path) -> dict[Path, ProductName]:
    """Return the parsed name of every Phase 3 product file below the workspace, in path order."""
    products: dict[Path, ProductName] = {}
    for path in sorted(workspacePath.rglob("*.fits")):
        parsed = parse_product_name(path.name)
        if parsed is not None:
            products[path] = parsed
    return products


def find_phase3_files(workspacePath: Path) -> list[Path]:
    """Return every Phase 3 product file below the workspace, failed products included, in path order."""
    return list(_parse_products(workspacePath))


def checker_failures(path: Path) -> list[str]:
    """Return one message per failure that the Phase 3 checker reports for the file.

    Each message is `<file name>: [<check>] <message>`. Warnings are not failures.
    """
    return [
        f"{path.name}: [{finding.check}] {finding.message}"
        for finding in check_phase3(path)
        if finding.severity == FAILURE
    ]


def _unfailed_matches(products: dict[Path, ProductName], want: ExpectedProduct) -> list[Path]:
    return [
        path
        for path, name in products.items()
        if not name.isFailed and (name.arms, name.mode) == (want.arms, want.mode)
    ]


def _count_problem(want: ExpectedProduct, matches: list[Path]) -> str | None:
    if len(matches) == 1:
        return None
    found = f"{len(matches)}: {', '.join(path.name for path in matches)}" if matches else "none"
    return f"expected one {'+'.join(want.arms)} {want.mode} Phase 3 product, found {found}"


def find_product(workspacePath: Path, expected: ExpectedProduct) -> Path:
    """Return the one Phase 3 product of the expected kind below the workspace.

    A product that the checker rejected (`_FAILED`) does not count. Raises `LookupError` when there is none or
    more than one.
    """
    matches = _unfailed_matches(_parse_products(workspacePath), expected)
    problem = _count_problem(expected, matches)
    if problem is not None:
        raise LookupError(problem)
    return matches[0]


def phase3_product_problems(workspacePath: Path, expected: Sequence[ExpectedProduct]) -> list[str]:
    """Return one message per way the workspace's Phase 3 products differ from the expected ones.

    An empty list means the workspace holds each expected product once, no product the checker rejected (it renames
    those `_FAILED`), no other product, and every product passes the checker.
    """
    products = _parse_products(workspacePath)
    rejected = [path for path, name in products.items() if name.isFailed]
    good = [path for path, name in products.items() if not name.isFailed]
    problems = [f"the checker rejected {path.name}" for path in rejected]

    claimed: set[Path] = set()
    for want in expected:
        matches = _unfailed_matches(products, want)
        claimed.update(matches)
        problem = _count_problem(want, matches)
        if problem is not None:
            problems.append(problem)
    problems.extend(f"unexpected Phase 3 product {path.name}" for path in good if path not in claimed)

    for path in good:
        problems.extend(checker_failures(path))
    return problems
