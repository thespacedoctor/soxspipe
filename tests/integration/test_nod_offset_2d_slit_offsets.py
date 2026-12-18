"""The 2D spectrum of a nod or an offset lines its orders up along the slit with the object trace (DY-2649).

The harness of ``test_nod_b_only_2d_spectrum`` runs the stacked pass with the real rectification. Both orders of the
synthetic map read the same detector rows at a different slit scale, so an object on one row sits at a different slit
position in each order, as flexure makes a real object do. The traces report those positions over wavelengths that
overlap, which the helper needs to compare the orders.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.slit_alignment import build_two_d_map_images
from soxspipe.recipes import soxs_offset
from soxspipe.recipes.nod_2d_pair import NodPairAlignment
from tests.integration.test_nod_b_only_2d_spectrum import NAMES, SHAPE, _nod, _warnings
from tests.unit._full_slit_scene import ARCSEC_PER_PIXEL, TRACE_ROW

pytestmark = pytest.mark.integration

OBJECT_COUNTS = 400.0
# THE OBJECT SITS 9 ROWS ABOVE THE SLIT CENTRE AT A AND 5 ROWS ABOVE IT AT B, SO THE JUMP BETWEEN THE ORDERS IS
# 0.9 ARCSEC AT A AND 0.5 ARCSEC AT B
OBJECT_ROWS = {"A": TRACE_ROW + 9, "B": TRACE_ROW + 5}
JUMP_ARCSEC = 9 * (ARCSEC_PER_PIXEL[11] - ARCSEC_PER_PIXEL[10])
SLIT_STEP_ARCSEC = 0.4
RELATIVE_MESSAGE = "their slit positions are relative and not tied to the slit centre"
UNCORRECTED_MESSAGE = "uncorrected"
RECIPES = ["soxs-nod", "soxs-offset"]


def _objects() -> dict[str, np.ndarray]:
    rows = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]][0]
    return {position: np.where(rows == row, OBJECT_COUNTS, 0.0) for position, row in OBJECT_ROWS.items()}


def _traces(scatterArcsec: float = 0.0) -> dict[str, pd.DataFrame]:
    """Return the trace samples of each extraction: the slit position of the object row in both orders."""
    wavelength = np.linspace(500.0, 503.0, 30)
    scatter = scatterArcsec * np.where(np.arange(30) % 2, 1.0, -1.0)
    return {
        position: pd.concat(
            pd.DataFrame(
                {
                    "order": order,
                    "wavelength": wavelength,
                    "slit_position": (row - TRACE_ROW) * ARCSEC_PER_PIXEL[order] + scatter,
                }
            )
            for order in (10, 11)
        )
        for position, row in OBJECT_ROWS.items()
    }


def _reduce(
    log: Any,
    tmpPath: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    traceTables: Any,
    detectedFractions: dict[str, float] | None = None,
    traced: str = "AB",
) -> Any:
    """Run the stacked pass of the recipe and write its 2D spectrum."""
    recipe = _nod(
        log,
        tmpPath,
        monkeypatch,
        traced,
        recipeName,
        objects=_objects(),
        traceTables=traceTables,
        detectedFractions=detectedFractions,
    )
    if recipeName == "soxs-offset":
        recipe.__class__ = soxs_offset
        stacked = recipe._reduce_stacked_offset_pair(["A", "A"], ["B", "B"], "orders.fits", False)
    else:
        rows, columns = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]].astype(float)
        mapImages = build_two_d_map_images(
            500.0 + 0.1 * columns, ARCSEC_PER_PIXEL[10] * (rows - TRACE_ROW), np.full(SHAPE, 10.0)
        )
        stacked = recipe._reduce_stacked_ab_pair(
            ["A", "A"],
            ["B", "B"],
            "orders.fits",
            False,
            frameNames=NAMES,
            pairAlignment=NodPairAlignment(None, mapImages),
        )
    recipe._write_rectified_2d_products(stacked.rectified)
    recipe._report_unwritten_2d()
    return recipe


def _peaks(path: Path) -> tuple[float, float]:
    """Return the slit position (arcsec) of the object in the order-10 half and in the order-11 half of a 2D file."""
    flux = np.where(fits.getdata(path, "QUAL") == 0, fits.getdata(path, "FLUX").astype(float), np.nan)
    header = fits.getheader(path, "FLUX")
    slit = header["CRVAL2"] + header["CDELT2"] * (np.arange(flux.shape[0]) + 1 - header["CRPIX2"])

    def centroid(columns: np.ndarray) -> float:
        profile = np.nan_to_num(np.nanmedian(columns, axis=1))
        weight = np.where(profile > 0.1 * profile.max(), profile, 0.0)
        return float(np.sum(weight * slit) / np.sum(weight))

    return centroid(flux[:, :10]), centroid(flux[:, -10:])


@pytest.mark.parametrize("recipeName", RECIPES)
def test_the_orders_line_up_on_the_object_trace_and_the_log_warns_that_the_slit_position_is_relative(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeName: str
) -> None:
    # ACT
    recipe = _reduce(log, tmp_path, monkeypatch, recipeName, _traces())

    # ASSERT: THE OBJECT OF A NOD IS THE AVERAGE OF BOTH POSITIONS, WITH ONE SET OF OFFSETS, SO IT IS ONE PEAK
    blue, red = _peaks(tmp_path / "SYNTHETIC_2D.fits")
    assert red == pytest.approx(blue, abs=0.25 * SLIT_STEP_ARCSEC)
    assert sum(RELATIVE_MESSAGE in message for message in _warnings(log)) == 1
    assert not any(UNCORRECTED_MESSAGE in message for message in _warnings(log))
    sources = recipe.qc.set_index("qc_name")["qc_value"]
    assert [sources["ORD10 2D SLIT SRC"], sources["ORD11 2D SLIT SRC"]] == ["trace", "trace"]


@pytest.mark.parametrize("recipeName", RECIPES)
def test_a_trace_too_faint_to_measure_leaves_the_2d_spectrum_uncorrected_and_warns(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeName: str
) -> None:
    # ACT: THE SAMPLES SCATTER BY 2 ARCSEC, SO NO ORDER HAS A USABLE TRACE
    recipe = _reduce(log, tmp_path, monkeypatch, recipeName, _traces(scatterArcsec=2.0))

    # ASSERT
    blue, red = _peaks(tmp_path / "SYNTHETIC_2D.fits")
    assert red - blue == pytest.approx(JUMP_ARCSEC, abs=0.25 * SLIT_STEP_ARCSEC)
    assert recipe.unwrittenProducts == ()
    assert sum(UNCORRECTED_MESSAGE in message for message in _warnings(log)) == 1
    assert not any(RELATIVE_MESSAGE in message for message in _warnings(log))


@pytest.mark.parametrize(
    ("recipeName", "traced", "fractions", "isShifted"),
    [
        ("soxs-offset", "AB", {"A": 0.59, "B": 0.9}, False),
        ("soxs-offset", "AB", {"A": 0.6, "B": 0.9}, True),
        ("soxs-nod", "AB", {"A": 0.59, "B": 0.9}, False),
        ("soxs-nod", "AB", {"A": 0.9, "B": 0.59}, False),
        ("soxs-nod", "AB", {"A": 0.6, "B": 0.6}, True),
        ("soxs-nod", "A", {"A": 0.9, "B": 0.05}, True),
        ("soxs-nod", "B", {"A": 0.05, "B": 0.9}, True),
    ],
)
def test_a_frame_whose_trace_was_detected_in_under_60_percent_of_the_samples_is_not_shifted(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    traced: str,
    fractions: dict[str, float],
    isShifted: bool,
) -> None:
    # ACT: THE FITTED TRACES ARE SMOOTH, AS THEY ALSO ARE FOR A FAINT OBJECT. A NOD TAKES THE LOWER FRACTION OF THE
    # POSITIONS THAT ITS 2D SPECTRUM HOLDS, AND A POSITION WITH NO TRACE DOES NOT COUNT
    recipe = _reduce(log, tmp_path, monkeypatch, recipeName, _traces(), fractions, traced)

    # ASSERT
    sources = recipe.qc.set_index("qc_name")["qc_value"]
    assert sources["ORD10 2D SLIT SRC"] == ("trace" if isShifted else "none")
    assert (tmp_path / "SYNTHETIC_2D.fits").exists()
    assert sum("too faint" in message for message in _warnings(log)) == (0 if isShifted else 1)
