"""A stare recipe double and the stacks of two nod positions, for the tests of the nod-as-stare tail (DY-2367).

The double has only what the tail methods read. The tests replace the heavy collaborators (extraction, stacking, flux
calibration) with spies, so no routing or calibration frame is needed.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from soxspipe.recipes import soxs_stare
from soxspipe.recipes.nod_stare_stacking import position_stack, reduction_inputs, stack_extraction
from tests.factories.bare_recipes import bare_recipe
from tests.factories.dataframes import product_table, qc_table
from tests.factories.frames import synthetic_ccd

# THE ORDER JOINS OF THE EXTRACTION OF EACH POSITION
JOINS = {"A": {"10-11": 11}, "B": {"10-11": 12}}
# THE HEADER CARD THAT HOLDS THE NOD OFFSET (ARCSEC)
OFFSET_KEYWORD = "ESO SEQ CUMOFF Y"


def tail_inputs() -> reduction_inputs:
    """Return reduction inputs that name no calibration frame."""
    return reduction_inputs(False, False, False, "order.fits", "disp.fits", "map.fits", False)


def position_stacks() -> list[position_stack]:
    """Return the stacks of the A and the B position, each of synthetic prepared frames."""
    stacks = []
    for position, seed in (("A", 10), ("B", 20)):
        notFlattened = synthetic_ccd(seed=seed, prepared=True)
        flattened = synthetic_ccd(seed=seed + 1, prepared=True)
        uncovered = np.zeros(notFlattened.data.shape, dtype=bool)
        stacks.append(
            position_stack(position, [synthetic_ccd(seed=seed + 2, prepared=True)], notFlattened, flattened, uncovered)
        )
    return stacks


def position_extraction(
    position: str, rectified: tuple[Any, ...] = (), traceFallback: bool = False
) -> stack_extraction:
    """Return the extraction of one position, with the rectified orders it kept."""
    return stack_extraction(
        productPath=None,
        combinedObject=synthetic_ccd(seed=7, prepared=True),
        mergedSpectrum=None,
        orderJoins=JOINS[position],
        extractionPath=False,
        responseInputs=None,
        notFlatPath=None,
        notFlatSpectrum=None,
        traceFallback=traceFallback,
        slitEdgeSpill=False,
        extractionNotes=[],
        rectified=rectified,
    )


def tail_recipe(log: Any) -> soxs_stare:
    """Return a stare recipe in nod mode that holds only the state the tail methods read."""
    recipe = bare_recipe(
        soxs_stare,
        log,
        qc=qc_table(),
        products=product_table().iloc[0:0].copy(),
        onTargetFrames=None,
        generateReponseCurve=False,
        reduceNodAsStare=True,
        recipeName="soxs-stare",
        dateObs="2024-01-02T00:00:00",
        kw={"NOD_CUMULATIVE_OFFSETY": OFFSET_KEYWORD}.__getitem__,
        sofName="SOF",
        filenameTemplate="SOF_STAREMODE.fits",
        recipeSettings={},
        subtractSky=True,
    )
    return recipe


def spy_finish(recipe: soxs_stare, monkeypatch: pytest.MonkeyPatch) -> dict[str, list[tuple[Any, ...]]]:
    """Replace the flux calibration, the ASCII writer and the plot of the tail with recorders."""
    calls: dict[str, list[tuple[Any, ...]]] = {"fluxCal": [], "ascii": [], "plot": []}
    monkeypatch.setattr(
        recipe, "_flux_calibrate_spectrum", lambda *args: calls["fluxCal"].append(args) or "fluxcal.fits"
    )
    monkeypatch.setattr(recipe, "_write_ascii_spectrum", lambda *args: calls["ascii"].append(args))
    monkeypatch.setattr(recipe, "_plot_merged_spectrum_qcs", lambda *args: calls["plot"].append(args))
    return calls
