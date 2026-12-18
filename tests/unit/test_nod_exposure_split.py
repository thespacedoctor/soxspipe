"""The split warning compares frames with missing grouping cards, but not frames with no exposure time (DY-2702)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nod_exposure_split import MISSING_EXPTIME, NODDING_TECHNIQUE, warn_of_split_nod_templates

pytestmark = pytest.mark.unit

GROUPING_KEYS = ["eso seq arm", "eso dpr tech", "slit", "exptime"]


def _nod_frames(exptimes: tuple[float, ...], **columns: Any) -> pd.DataFrame:
    """Return one nodding frame of one template for each exposure time, with ``columns`` replaced."""
    frames = pd.DataFrame(
        {
            "eso tpl name": "NOD",
            "eso tpl start": "2024-01-02T00:00:00",
            "eso obs id": 1,
            "object": "STAR",
            "eso seq arm": "VIS",
            "eso dpr tech": NODDING_TECHNIQUE,
            "slit": "SLIT1.0",
            "exptime": exptimes,
        }
    )
    return frames.assign(**columns)


def _split_warnings(log: Any, frames: pd.DataFrame) -> list[str]:
    """Return the warnings the split check logs for ``frames``."""
    warn_of_split_nod_templates(frames, GROUPING_KEYS, log, set())
    return [message for level, message in log.messages if level == "warning"]


@pytest.mark.parametrize("column", ["eso obs id", "object", "slit"])
def test_a_split_template_with_a_missing_grouping_value_is_still_warned_about(log: Any, column: str) -> None:
    # ARRANGE
    frames = _nod_frames((1886.0, 961.0), **{column: np.nan})

    # ACT
    warnings = _split_warnings(log, frames)

    # ASSERT
    assert len(warnings) == 1
    assert "VIS: 1886 s, 961 s" in warnings[0]


@pytest.mark.parametrize("missing", [MISSING_EXPTIME, np.nan])
def test_a_frame_with_no_exposure_time_is_not_compared(log: Any, missing: float) -> None:
    # ARRANGE
    frames = _nod_frames((1886.0, missing))

    # ACT
    warnings = _split_warnings(log, frames)

    # ASSERT
    assert warnings == []
