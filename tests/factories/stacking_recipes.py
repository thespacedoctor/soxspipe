"""An unconstructed nod or stare recipe that can run ``stack_extractions``, and an input spectrum for it."""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from astropy import units as u

from soxspipe.recipes import soxs_stare

from .dataframes import qc_table
from .frames import synthetic_ccd
from .log_grid import VIS_GRID_STEP_KMS, grid_point_nm
from .settings import pipeline_settings

STACKING_SOF_NAME = "20251212T045200_VIS_1X1_1_NOD_OBJ_SOXS"


def stacking_recipe(recipeClass: type, log: Any, tmpPath: Path, monkeypatch: pytest.MonkeyPatch, marker: str) -> Any:
    """Return an unconstructed recipe that can run `stack_extractions`, with the SNR QCs passed through."""
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.toolkit"),
        "add_snr_efficiency_qcs",
        lambda **kwargs: kwargs["qcTable"],
    )
    recipe = recipeClass.__new__(recipeClass)
    recipe.log = log
    recipe.arm = "VIS"
    recipe.recipeName = "soxs-stare" if recipeClass is soxs_stare else "soxs-nod"
    recipe.sofName = STACKING_SOF_NAME
    recipe.productNameMarker = marker
    recipe.settings = pipeline_settings(tmpPath)
    recipe.productDir = str(tmpPath)
    _, recipe.products = recipe._empty_qc_and_product_tables(pd)
    recipe.qc = qc_table().iloc[0:0].copy()
    recipe.masterHeaderFrame = synthetic_ccd(shape=(3, 3), prepared=True)
    recipe.detectorParams = {"log-wavelength-step-kms": VIS_GRID_STEP_KMS}
    recipe.update_fits_keywords = lambda **_: None
    return recipe


def stacking_spectrum(flux: float, sky: float = 1.0, variance: float = 4.0) -> pd.DataFrame:
    """Return an order-merged spectrum of one wavelength, shaped like the extraction's output."""
    return pd.DataFrame(
        {
            "WAVE": [grid_point_nm(500.0) * u.nm],
            "FLUX_COUNTS": [flux],
            "ERR_COUNTS": [variance**0.5],
            "SKY_COUNTS": [sky],
            "SNR": [0.0],
            "FLUX_DENSITY_COUNTS": [flux],
        }
    )
