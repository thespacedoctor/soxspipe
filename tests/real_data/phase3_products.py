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


def find_phase3_files(workspacePath: Path) -> list[Path]:
    """Return every Phase 3 product file below the workspace, failed products included, in path order."""
    return sorted(path for path in workspacePath.rglob("*.fits") if parse_product_name(path.name) is not None)


def checker_failures(path: Path) -> list[str]:
    """Return one message per failure that the Phase 3 checker reports for the file.

    Each message is `<file name>: [<check>] <message>`. Warnings are not failures.
    """
    return [
        f"{path.name}: [{finding.check}] {finding.message}"
        for finding in check_phase3(path)
        if finding.severity == FAILURE
    ]


def phase3_product_problems(workspacePath: Path, expected: Sequence[ExpectedProduct]) -> list[str]:
    """Return one message per way the workspace's Phase 3 products differ from the expected ones.

    An empty list means the workspace holds each expected product once, no product the checker rejected (it renames
    those `_FAILED`), no other product, and every product passes the checker.
    """
    problems: list[str] = []
    names = {path: parse_product_name(path.name) for path in find_phase3_files(workspacePath)}
    rejected = [path for path, name in names.items() if name.isFailed]
    good = [path for path in names if path not in rejected]
    problems.extend(f"the checker rejected {path.name}" for path in rejected)

    claimed: set[Path] = set()
    for want in expected:
        matches = [path for path in good if (names[path].arms, names[path].mode) == (want.arms, want.mode)]
        claimed.update(matches)
        if len(matches) != 1:
            found = f"{len(matches)}: {', '.join(path.name for path in matches)}" if matches else "none"
            problems.append(f"expected one {'+'.join(want.arms)} {want.mode} Phase 3 product, found {found}")
    problems.extend(f"unexpected Phase 3 product {path.name}" for path in good if path not in claimed)

    for path in good:
        problems.extend(checker_failures(path))
    return problems
