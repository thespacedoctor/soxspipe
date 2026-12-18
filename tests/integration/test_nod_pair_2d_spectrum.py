"""A nod whose A-B and B-A differences are extracted one by one still has both in its 2D spectrum (DY-2786).

The harness of ``test_nod_b_only_2d_spectrum`` runs the stacked pass, with an object at one slit position in the A
frames and at another in the B frames. The A frames are 30 counts brighter than the B frames. That level cancels in
the average of the A-B and the B-A difference and stays in the A-B difference, so it tells the two apart.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.nod_shift_and_add import shift_and_add_plan
from soxspipe.commonutils.slit_alignment import build_two_d_map_images
from soxspipe.recipes.nod_2d_pair import NO_SHIFT_MESSAGE, NodPairAlignment
from tests.integration.test_nod_b_only_2d_spectrum import (
    LEVELS,
    NAMES,
    PROVENANCE,
    SHAPE,
    _nod,
    _provenance,
    _warnings,
)
from tests.unit._full_slit_scene import ARCSEC_PER_PIXEL, TRACE_ROW

pytestmark = pytest.mark.integration

ORDER = 10
OBJECT_COUNTS = 400.0
# THE OBJECT SITS 4 ROWS ABOVE THE SLIT CENTRE AT A AND 4 ROWS BELOW IT AT B
OBJECT_ROWS = {"A": TRACE_ROW + 4, "B": TRACE_ROW - 4}
SHIFT_ARCSEC = (OBJECT_ROWS["B"] - OBJECT_ROWS["A"]) * ARCSEC_PER_PIXEL[ORDER]
PEDESTAL = LEVELS["A"] - LEVELS["B"]


def _objects() -> dict[str, np.ndarray]:
    rows = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]][0]
    return {position: np.where(rows == row, OBJECT_COUNTS, 0.0) for position, row in OBJECT_ROWS.items()}


def _traces() -> dict[str, pd.DataFrame]:
    """Return the trace samples each extraction reports: the object row as a slit position, in order 10."""
    wavelength = np.linspace(500.0, 503.0, 30)
    return {
        position: pd.DataFrame(
            {
                "order": np.repeat([10, 11], len(wavelength)),
                "wavelength": np.tile(wavelength, 2),
                "slit_position": (row - TRACE_ROW) * ARCSEC_PER_PIXEL[ORDER],
            }
        )
        for position, row in OBJECT_ROWS.items()
    }


def _map_images() -> Any:
    """Return map images of the synthetic detector. Every pixel is in order 10, whose scale moves the whole frame."""
    rows, columns = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]].astype(float)
    return build_two_d_map_images(
        500.0 + 0.1 * columns, ARCSEC_PER_PIXEL[ORDER] * (rows - TRACE_ROW), np.full(SHAPE, float(ORDER))
    )


def _reduce(recipe: Any, plan: shift_and_add_plan | None) -> None:
    alignment = NodPairAlignment(plan, _map_images())
    stacked = recipe._reduce_stacked_ab_pair(
        ["A", "A"], ["B", "B"], "orders.fits", False, frameNames=NAMES, pairAlignment=alignment
    )
    recipe._write_rectified_2d_products(stacked.rectified)
    recipe._report_unwritten_2d()


def _slit_profile(path: Path) -> np.ndarray:
    """Return the median flux of each slit row of the order-10 half of a 2D file."""
    flux = fits.getdata(path, "FLUX").astype(float)
    qual = fits.getdata(path, "QUAL")
    return np.nanmedian(np.where(qual == 0, flux, np.nan)[:, :10], axis=1)


def _science(log: Any, tmpPath: Path, monkeypatch: pytest.MonkeyPatch, traceTables: Any = None) -> Any:
    return _nod(log, tmpPath, monkeypatch, "AB", "soxs-nod", objects=_objects(), traceTables=traceTables)


def _assert_is_average(profile: np.ndarray) -> None:
    """Check for the object once, two half-depth negatives, and no pedestal."""
    finite = profile[np.isfinite(profile)]
    assert np.median(finite) == pytest.approx(0.0, abs=0.5)
    assert finite.max() > PEDESTAL
    assert finite.min() == pytest.approx(-0.5 * finite.max(), rel=0.1)


def test_a_throw_too_short_to_extract_the_average_still_puts_both_positions_in_the_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE ALIGNMENT MEASURED THE SHIFT. THE TRACE TABLES HAVE NO SLIT POSITIONS, SO THEY GIVE NONE
    recipe = _science(log, tmp_path, monkeypatch)
    spectra: list[Any] = []
    stack = recipe.stack_extractions
    monkeypatch.setattr(recipe, "stack_extractions", lambda each, **kw: spectra.append(each) or stack(each, **kw))

    # ACT
    _reduce(recipe, shift_and_add_plan({ORDER: SHIFT_ARCSEC}, _map_images()))

    # ASSERT: THE 1D SPECTRUM IS STILL MADE FROM TWO EXTRACTIONS
    _assert_is_average(_slit_profile(tmp_path / "SYNTHETIC_2D.fits"))
    assert [len(each) for each in spectra] == [2]
    frames = [*PROVENANCE["A"], *PROVENANCE["B"]]
    assert _provenance(tmp_path / "SYNTHETIC_SPECTRUM.fits") == frames
    assert _provenance(tmp_path / "SYNTHETIC_2D.fits") == frames
    assert NO_SHIFT_MESSAGE not in _warnings(log)


def test_with_no_order_aligned_in_both_groups_the_traces_of_the_extractions_give_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = _science(log, tmp_path, monkeypatch, _traces())

    # ACT
    _reduce(recipe, None)

    # ASSERT
    _assert_is_average(_slit_profile(tmp_path / "SYNTHETIC_2D.fits"))
    assert _provenance(tmp_path / "SYNTHETIC_2D.fits") == _provenance(tmp_path / "SYNTHETIC_SPECTRUM.fits")
    assert NO_SHIFT_MESSAGE not in _warnings(log)


def test_a_wrong_shift_of_the_alignment_does_not_cancel_the_object_when_the_extractions_traced_it(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: B-A IS THE NEGATIVE OF A-B, SO AN AVERAGE WITH NO SHIFT IS ZERO EVERYWHERE
    recipe = _science(log, tmp_path, monkeypatch, _traces())

    # ACT
    _reduce(recipe, shift_and_add_plan({ORDER: 0.0}, _map_images()))

    # ASSERT
    _assert_is_average(_slit_profile(tmp_path / "SYNTHETIC_2D.fits"))


def test_a_shift_that_cannot_be_measured_leaves_the_a_minus_b_frame_and_warns(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE TRACE TABLES HAVE NO SLIT POSITIONS
    recipe = _science(log, tmp_path, monkeypatch)

    # ACT
    _reduce(recipe, None)

    # ASSERT: THE LEVEL BETWEEN THE FRAMES IS STILL THERE
    profile = _slit_profile(tmp_path / "SYNTHETIC_2D.fits")
    assert np.nanmedian(profile) > 1
    assert _warnings(log).count(NO_SHIFT_MESSAGE) == 1
    assert _provenance(tmp_path / "SYNTHETIC_2D.fits") == _provenance(tmp_path / "SYNTHETIC_SPECTRUM.fits")


@pytest.mark.parametrize("traced", ["A", "B"])
def test_a_position_with_no_trace_stays_out_of_the_2d_spectrum_also_when_the_shift_is_known(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, traced: str
) -> None:
    # ARRANGE
    recipe = _nod(log, tmp_path, monkeypatch, traced, "soxs-nod", objects=_objects())

    # ACT
    _reduce(recipe, shift_and_add_plan({ORDER: SHIFT_ARCSEC}, _map_images()))

    # ASSERT
    sign = 1 if traced == "A" else -1
    assert np.sign(np.nanmedian(_slit_profile(tmp_path / "SYNTHETIC_2D.fits"))) == sign
    assert _provenance(tmp_path / "SYNTHETIC_2D.fits") == PROVENANCE[traced]
    assert NO_SHIFT_MESSAGE not in _warnings(log)


def test_a_standard_star_holds_no_position_and_does_not_warn(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = _nod(log, tmp_path, monkeypatch, "AB", "soxs-nod-std", objects=_objects())

    # ACT
    _reduce(recipe, None)

    # ASSERT
    assert not (tmp_path / "SYNTHETIC_2D.fits").exists()
    assert NO_SHIFT_MESSAGE not in _warnings(log)
