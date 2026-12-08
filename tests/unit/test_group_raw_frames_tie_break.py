"""A group that ignores some grouping keys keeps the value of its earliest frame, whatever the row order (DY-2671)."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from soxspipe.commonutils.data_organiser import data_organiser
from soxspipe.commonutils.group_minimum_frames import SETUP_AND_NIGHT_LOOSE_KEYS

pytestmark = pytest.mark.unit

KEYS = ["eso seq arm"]


def _frames(rows: list[tuple[str, float, int, int]]) -> pd.DataFrame:
    """Return frames of one setup from (filepath, mjd-obs, obs id, nexp) rows, in the order given."""
    return pd.DataFrame(
        {
            "eso seq arm": "VIS",
            "file": [Path(path).name for path, *_ in rows],
            "filepath": [path for path, *_ in rows],
            "mjd-obs": [mjd for _, mjd, *_ in rows],
            "date-obs": "2024-01-02T00:00:00.000",
            "eso obs id": [obsId for *_, obsId, _ in rows],
            "eso tpl nexp": [nexp for *_, nexp in rows],
        }
    )


def _group(frames: pd.DataFrame) -> pd.DataFrame:
    organiser = SimpleNamespace(filterKeywordsExtras=["mjd-obs"])
    return data_organiser._group_raw_frames(
        organiser, frames, list(KEYS), addFilepaths=True, looseKeywords=SETUP_AND_NIGHT_LOOSE_KEYS
    )


TIED = [("./raw/b.fits", 60000.0, 2, 8), ("./raw/a.fits", 60000.0, 1, 6)]
EARLIER = [("./raw/z.fits", 60000.5, 1, 6), ("./raw/y.fits", 60000.0, 2, 8)]


@pytest.mark.parametrize("order", [TIED, TIED[::-1]])
def test_frames_taken_at_one_time_give_the_value_of_the_first_filepath_in_any_row_order(
    order: list[tuple[str, float, int, int]],
) -> None:
    # ARRANGE
    frames = _frames(order)

    # ACT
    group = _group(frames)

    # ASSERT
    assert group["eso obs id"].tolist() == [1]
    assert group["eso tpl nexp"].tolist() == [6]
    assert group["filepaths"].iloc[0] == ["./raw/a.fits", "./raw/b.fits"]


@pytest.mark.parametrize("order", [EARLIER, EARLIER[::-1]])
def test_the_earliest_frame_gives_the_value_whatever_its_filepath(order: list[tuple[str, float, int, int]]) -> None:
    # ARRANGE
    frames = _frames(order)

    # ACT
    group = _group(frames)

    # ASSERT
    assert group["eso obs id"].tolist() == [2]
    assert group["eso tpl nexp"].tolist() == [8]
