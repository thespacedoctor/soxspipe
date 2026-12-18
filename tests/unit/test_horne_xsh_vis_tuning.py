"""X-Shooter VIS sky tuning, end to end on one synthetic order with blended OH doublets (DY-2730)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.horne_extraction import horne_extraction
from tests.unit._horne_vis_scene import applied_shift, build_extractor, night_header, qc_by_name, without_flexure_model

pytestmark = pytest.mark.unit

ORDER = 16
PIXEL_NM = 0.02
# THE LINE WIDTH (GAUSSIAN SIGMA) AT R = 8900 NEAR 900 nm
LINE_SIGMA_NM = 0.043
# THE SKY LINES APPEAR THIS FAR RED OF THEIR CATALOGUE WAVELENGTHS
LINE_OFFSET_NM = 0.03
# THE SKY FEATURES SIT ALTERNATELY THIS FAR RED AND BLUE OF THAT, ABOUT THE SCATTER OF A REAL X-SHOOTER VIS ORDER. WITH
# NO SCATTER THE SIGMA CLIP REJECTS A DOUBLET FOR 0.001 nm, THE GAP BETWEEN ITS HALF-MAXIMUM CENTRE AND ITS CENTROID
LINE_SCATTER_NM = 0.0015
# EACH DOUBLET IS CLOSER THAN THE SCALED X-SHOOTER MERGE GAP (0.0536 nm). ITS OBSERVED CENTRE IS THE FLUX-WEIGHTED MEAN,
# 0.017 nm FROM THE NEARER COMPONENT
DOUBLET_GAP_NM = 0.05
DOUBLET_FLUXES = (10.0, 20.0)
FEATURE_SPACING_NM = 4.0


def _catalogue(nSingles: int, nDoublets: int) -> pd.DataFrame:
    """*return singles then doublets, evenly spaced, every row flagged as the shipped X-Shooter table flags them*"""
    starts = 902.0 + FEATURE_SPACING_NM * np.arange(nSingles + nDoublets)
    rows = [(start, sum(DOUBLET_FLUXES)) for start in starts[:nSingles]]
    for start in starts[nSingles:]:
        rows += [(start, DOUBLET_FLUXES[0]), (start + DOUBLET_GAP_NM, DOUBLET_FLUXES[1])]
    return pd.DataFrame(rows, columns=["WAVELENGTH", "FLUX"]).assign(ISOLATED=True)


def _order_scene(catalogue: pd.DataFrame) -> pd.DataFrame:
    """*return one order whose sky holds every catalogue row as a Gaussian line, moved by the offset and scatter*"""
    wavelength = np.arange(900.0, catalogue["WAVELENGTH"].max() + 2.0, PIXEL_NM)
    wavelengths = catalogue["WAVELENGTH"].to_numpy()
    # BOTH COMPONENTS OF A DOUBLET ARE ONE FEATURE, SO THEY MOVE TOGETHER
    feature = np.round((wavelengths - wavelengths[0]) / FEATURE_SPACING_NM).astype(int)
    centres = wavelengths + LINE_OFFSET_NM + LINE_SCATTER_NM * np.where(feature % 2, 1.0, -1.0)
    profiles = np.exp(-0.5 * ((wavelength[:, None] - centres) / LINE_SIGMA_NM) ** 2)
    skyFlux = 1.0 + profiles @ catalogue["FLUX"].to_numpy()
    return pd.DataFrame({"order": ORDER, "wavelengthMean": wavelength, "pixelScaleNm": PIXEL_NM, "skyFlux": skyFlux})


def _xsh_vis_extractor(log: object, tmp_path: Path, catalogue: pd.DataFrame) -> horne_extraction:
    extractor = without_flexure_model(build_extractor(log, tmp_path, night_header(), detectorParams={}, inst="xsh"))
    # THE SHARED BUILDER REPLACES THE CALIBRATION-LINE LOOKUP, WHICH THIS TEST MUST RUN
    del extractor._get_local_skylines_for_order
    extractor.arm = "VIS"
    extractor.settings = {"instrument": "xsh"}
    extractor.skylinesDF = catalogue
    return extractor


@pytest.mark.parametrize(
    ("nSingles", "nDoublets"),
    [
        # WITH PER-ROW LINES THE MEDIAN SHIFT TAKES THE COMPONENT BIAS OF THE DOUBLETS
        pytest.param(1, 4, id="mostly-doublets"),
        # WITH PER-ROW LINES THE DOUBLET IS AN OUTLIER AND IS CLIPPED, SO ONE LINE IS LOST
        pytest.param(9, 1, id="one-doublet-among-single-lines"),
    ],
)
def test_xshooter_vis_tuning_recovers_the_shift_and_counts_each_doublet_once(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, nSingles: int, nDoublets: int
) -> None:
    # ARRANGE
    catalogue = _catalogue(nSingles, nDoublets)
    monkeypatch.setattr(toolkit, "get_skylines_dataframe", lambda *args, **kwargs: catalogue)
    extractor = _xsh_vis_extractor(log, tmp_path, catalogue)
    scene = _order_scene(catalogue)

    # ACT
    tuned = extractor.tune_wavelength_calibration_to_skylines(scene.copy(), "VIS")

    # ASSERT
    assert applied_shift(scene, tuned, ORDER) == pytest.approx(-LINE_OFFSET_NM, abs=0.003)
    source = qc_by_name(extractor, f"SKY SHIFT O{ORDER} SRC")
    assert source["qc_value"] == "measured"
    assert source["qc_comment"] == f"{nSingles + nDoublets} sky lines kept"
