"""Unit contracts for joining a path under a workspace root (DY-1702)."""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.workspace_paths import (
    expand_workspace_root,
    path_under_root,
    path_within,
    session_reduced_path,
)

pytestmark = pytest.mark.unit


@pytest.mark.parametrize("rootDir", [".", "./", ""])
def test_path_is_unchanged_when_the_root_is_the_current_directory(rootDir: str) -> None:
    assert path_under_root("./raw/2024-01-01/a.fits", rootDir) == "./raw/2024-01-01/a.fits"


def test_relative_path_is_joined_under_the_root_and_tidied() -> None:
    assert path_under_root("./sessions/s1/reduced", "/data/workspace") == "/data/workspace/sessions/s1/reduced"


def test_absolute_path_is_unchanged_whatever_the_root() -> None:
    assert path_under_root("/elsewhere/a.fits", "/data/workspace") == "/elsewhere/a.fits"


def test_leading_tilde_of_the_root_is_expanded(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))

    assert path_under_root("raw/a.fits", "~/workspace") == str(tmp_path / "workspace" / "raw" / "a.fits")


def test_workspace_root_expands_a_leading_tilde_only(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))

    assert expand_workspace_root("~/workspace") == f"{tmp_path}/workspace"
    assert expand_workspace_root("~") == str(tmp_path)
    assert expand_workspace_root("/data/a~b") == "/data/a~b"
    assert expand_workspace_root("/data/~/workspace") == "/data/~/workspace"
    assert expand_workspace_root("/data/workspace") == "/data/workspace"


def test_the_leading_reduced_folder_moves_under_the_session() -> None:
    assert session_reduced_path("./reduced/2024-01-01/a.fits", "base") == "./sessions/base/reduced/2024-01-01/a.fits"


@pytest.mark.parametrize(
    "path",
    ["/data/./reduced/a.fits", "./raw/reduced/a.fits", "./reduced_old/a.fits", "reduced/a.fits"],
)
def test_a_path_that_does_not_start_with_the_reduced_folder_is_unchanged(path: str) -> None:
    assert session_reduced_path(path, "base") == path


def test_the_reduced_folder_alone_moves_under_the_session() -> None:
    assert session_reduced_path("./reduced", "base") == "./sessions/base/reduced"


def test_no_session_leaves_the_path_unchanged() -> None:
    assert session_reduced_path("./reduced/a.fits", None) == "./reduced/a.fits"


def test_a_path_inside_an_owner_folder_resolves(tmp_path: Path) -> None:
    (tmp_path / "reduced").mkdir()

    assert (
        path_within(tmp_path / "reduced" / "a.fits", [tmp_path / "reduced"])
        == (tmp_path / "reduced" / "a.fits").resolve()
    )


def test_a_path_outside_every_owner_folder_gives_none(tmp_path: Path) -> None:
    (tmp_path / "reduced").mkdir()

    assert path_within(tmp_path / "other" / "a.fits", [tmp_path / "reduced"]) is None


def test_a_symlink_that_leaves_the_owner_folder_gives_none(tmp_path: Path) -> None:
    (tmp_path / "reduced").mkdir()
    (tmp_path / "outside").mkdir()
    (tmp_path / "reduced" / "link").symlink_to(tmp_path / "outside")

    assert path_within(tmp_path / "reduced" / "link" / "a.fits", [tmp_path / "reduced"]) is None
