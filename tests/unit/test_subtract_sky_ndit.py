"""``subtract_sky`` reads the frame's NDIT for its sky-fit noise model (DY-2323)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.unit.test_subtract_sky_default_path_golden import ARMS, run_default_subtractor

pytestmark = pytest.mark.unit

NDIT = 4
NDIT_CARD = "ESO DET NDIT"


def test_the_subtractor_reads_the_ndit_card_of_the_frame(log: Any, tmp_path: Path) -> None:
    # ACT
    subtractor, _ = run_default_subtractor(log, "NIR", tmp_path, {NDIT_CARD: NDIT})

    # ASSERT
    assert subtractor.ndit == NDIT


@pytest.mark.parametrize("arm", ARMS)
def test_the_subtractor_ndit_is_one_without_the_card_and_an_ndit_1_frame_gives_bit_identical_products(
    log: Any, tmp_path: Path, arm: str
) -> None:
    # ARRANGE: THE RUN WITHOUT THE CARD ALSO CARRIES THE NDIT-IS-ONE CHECK (DY-2637)
    withoutCardSubtractor, withoutCard = run_default_subtractor(log, arm, tmp_path / "none")

    # ACT
    withCard = run_default_subtractor(log, arm, tmp_path / "one", {NDIT_CARD: 1})[1]

    # ASSERT
    assert withoutCardSubtractor.ndit == 1
    for name, values in withoutCard.items():
        np.testing.assert_array_equal(withCard[name], values, err_msg=name)
