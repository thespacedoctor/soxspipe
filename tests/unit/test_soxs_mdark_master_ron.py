"""The NIR master dark's `QC MASTER RON` is its pixel-to-pixel noise, not its spatial spread (DY-2672, DY-2691).

The X-Shooter NIR darks carry a smooth, large dark signal (a gradient of about 200 e- across the frame), and a real
SOXS NIR master dark carries a gradient too (49 e- by standard deviation against 6.4 to 6.8 e- of pixel noise), so the
standard deviation of the stacked frame measured that signal and not the read noise. `soxs_mdark` measures a NIR
frame, of either instrument, from the differences of neighbouring pixels. SOXS UVB and VIS and X-Shooter UVB and VIS
stay on the standard deviation.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from astropy import units as u
from astropy.nddata import CCDData

from soxspipe.recipes import soxs_mdark

pytestmark = pytest.mark.unit

SHAPE = (256, 256)
TRUE_SIGMA = 8.0
# A GRADIENT OF 200 e- ACROSS THE FRAME, LIKE THE X-SHOOTER NIR DARK SIGNAL AND THE GRADIENT OF A SOXS NIR MASTER DARK
GRADIENT_AMPLITUDE = 200.0
# A 256 x 256 FRAME GIVES A NEIGHBOUR-DIFFERENCE MAD SIGMA PRECISE TO ABOUT 1%, SO 5% IS SAFE FOR A SEEDED DRAW
SIGMA_TOLERANCE = 0.05
HOT_PIXEL_LEVEL = 5000.0
CORRUPT_COLUMN_FRACTION = 0.6
CORRUPT_SIGMA = 1000.0


def _recipe(log: Any, instrument: str, arm: str = "NIR") -> soxs_mdark:
    recipe = soxs_mdark.__new__(soxs_mdark)
    recipe.log = log
    recipe.settings = {"instrument": instrument}
    recipe.arm = arm
    return recipe


def _frame(isMasked: bool = False, hotPixels: int = 0) -> CCDData:
    generator = np.random.default_rng(2672)
    gradient = np.linspace(0.0, GRADIENT_AMPLITUDE, SHAPE[1])[None, :] * np.ones(SHAPE)
    data = gradient + generator.normal(0.0, TRUE_SIGMA, SHAPE)
    mask = np.zeros(SHAPE, dtype=bool)
    for index in range(hotPixels):
        data[10 + index * 20, 10 + index * 20] = HOT_PIXEL_LEVEL
        mask[10 + index * 20, 10 + index * 20] = isMasked
    return CCDData(data.astype(np.float32), unit=u.electron, mask=mask)


def test_xsh_nir_master_ron_ignores_a_smooth_dark_signal(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, "xsh")
    frame = _frame()

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon == pytest.approx(TRUE_SIGMA, rel=SIGMA_TOLERANCE)
    assert masterRon < np.std(frame.data) / 5


def test_xsh_nir_master_ron_leaves_out_pairs_with_a_masked_pixel(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, "xsh")
    frame = _frame()
    # CORRUPT AND MASK 60% OF THE COLUMNS, SO KEEPING THEIR PAIRS WOULD MOVE THE MEDIAN FAR FROM TRUE_SIGMA
    corruptColumns = slice(0, int(SHAPE[1] * CORRUPT_COLUMN_FRACTION))
    frame.data[:, corruptColumns] += np.random.default_rng(1).normal(
        0.0, CORRUPT_SIGMA, (SHAPE[0], corruptColumns.stop)
    )
    frame.mask[:, corruptColumns] = True
    unmaskedRon = soxs_mdark._measure_master_ron(recipe, CCDData(frame.data, unit=u.electron))

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert unmaskedRon > 10 * TRUE_SIGMA
    assert masterRon == pytest.approx(TRUE_SIGMA, rel=SIGMA_TOLERANCE)


@pytest.mark.parametrize("shape", [SHAPE, (SHAPE[0], 1)])
def test_xsh_nir_master_ron_records_no_value_without_unmasked_pairs(log: Any, shape: tuple[int, int]) -> None:
    # ARRANGE
    recipe = _recipe(log, "xsh")
    frame = CCDData(np.ones(shape, dtype=np.float32), unit=u.electron, mask=np.full(shape, shape == SHAPE))

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon is np.ma.masked


@pytest.mark.parametrize("instrument", ["soxs", "SOXS"])
def test_soxs_nir_master_ron_ignores_a_smooth_dark_signal(log: Any, instrument: str) -> None:
    # ARRANGE
    recipe = _recipe(log, instrument)
    frame = _frame()

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon == pytest.approx(TRUE_SIGMA, rel=SIGMA_TOLERANCE)
    assert masterRon < np.std(frame.data) / 5


def test_soxs_nir_master_ron_leaves_out_pairs_with_a_masked_pixel(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, "soxs")
    frame = _frame(isMasked=True, hotPixels=5)

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon == pytest.approx(TRUE_SIGMA, rel=SIGMA_TOLERANCE)


def test_soxs_nir_master_ron_records_no_value_without_unmasked_pairs(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, "soxs")
    frame = CCDData(np.ones(SHAPE, dtype=np.float32), unit=u.electron, mask=np.ones(SHAPE, dtype=bool))

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon is np.ma.masked


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
@pytest.mark.parametrize("arm", ["UVB", "VIS"])
def test_uvb_and_vis_master_ron_is_still_the_masked_standard_deviation(log: Any, instrument: str, arm: str) -> None:
    # ARRANGE
    recipe = _recipe(log, instrument, arm=arm)
    frame = _frame()
    expected = np.std(np.ma.array(frame.data, mask=frame.mask))

    # ACT
    masterRon = recipe._measure_master_ron(frame)

    # ASSERT
    assert masterRon == expected
