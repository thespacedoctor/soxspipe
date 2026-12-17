"""A nod spectrum file tells which orders the rotator-flexure model shifted (DY-2486).

The science frame and the dispersion map are real FITS files, the frame with the ``ESO ADA ABSROT`` cards of a night
exposure and the map with none, as a daytime arc has. The extraction's wavelength correction runs on each nod position,
and the nod recipe writes the stacked spectrum with the real writer.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.recipes import soxs_nod
from tests.factories import synthetic_ccd
from tests.integration.test_merged_spectrum_header import NOD_NAMES, _frame, _recipe, _spectrum
from tests.unit._horne_vis_scene import KEYWORDS, build_extractor, build_sky_scene, vis_parameters

pytestmark = pytest.mark.integration

# THE FRAME TURNS FROM 80 TO 100 DEGREES, SO ITS MIDDLE IS AT 90, WHERE F_r = -1.272 px AND F_i = -0.896 px
START_DEG, END_DEG = 80.0, 100.0
R_PX, I_PX = -1.272, -0.896
PRED_CARD, RESID_CARD = "ESO QC SKY FLEX PRED PX", "ESO QC SKY FLEX RESID PX"


def _science_header(tmp_path: Path) -> fits.Header:
    """Write a science frame with the rotator cards and read its header back."""
    path = tmp_path / "science.fits"
    header = {key: _frame(1).header[key] for key in _frame(1).header}
    rotator = {
        KEYWORDS["ABSROT_START"]: START_DEG,
        KEYWORDS["ABSROT"]: END_DEG,
        KEYWORDS["PAR_ANG_START"]: -85.867,
    }
    synthetic_ccd(prepared=True, headerOverrides={**header, **rotator}).write(path, overwrite=True)
    return fits.getheader(path)


def _nod_spectrum_header(tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, scenes: list) -> fits.Header:
    """Correct the wavelengths of one extraction per scene into the recipe's QC table, and write the stack."""
    recipe = _recipe(soxs_nod, tmp_path, log, monkeypatch, NOD_NAMES)
    recipe.detectorParams = {**vis_parameters(), **recipe.detectorParams}
    for index, scene in enumerate(scenes):
        folder = tmp_path / f"position{index}"
        folder.mkdir()
        extractor = build_extractor(log, folder, {})
        extractor.skySubtractedFrame = SimpleNamespace(header=_science_header(folder))
        extractor.scienceHeaders = [extractor.skySubtractedFrame.header]
        extractor.recipeName, extractor.recipeSettings = recipe.recipeName, recipe.recipeSettings
        extractor.kw, extractor.qc = recipe.kw, recipe.qc
        extractor.notFlattened, extractor.objectTracePath = "", None
        extractor._correct_wavelengths(scene, "VIS")
        recipe.qc = extractor.qc
    _, filePath = recipe.stack_extractions([_spectrum()])
    return fits.getheader(filePath)


def _shift_px(header: fits.Header, order: int) -> float:
    return header[f"ESO QC SKY SHIFT O{order} PX"]


def test_nod_with_no_sky_lines_writes_the_model_shifts_and_the_prediction(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    lineless: list[pd.DataFrame] = [build_sky_scene(rHeight=0.0, iHeight=0.0) for _ in range(2)]

    # ACT
    header = _nod_spectrum_header(tmp_path, log, monkeypatch, lineless)

    # ASSERT
    assert header["ESO QC SKY TUNING"] == "skylines"
    assert (header["ESO QC SKY SHIFT O1 SRC"], header["ESO QC SKY SHIFT O4 SRC"]) == ("model", "model")
    assert (header["ESO QC SKY SHIFT O2 SRC"], header["ESO QC SKY SHIFT O3 SRC"]) == ("none", "none")
    assert _shift_px(header, 1) == pytest.approx(R_PX, abs=1e-3)
    assert _shift_px(header, 4) == pytest.approx(I_PX, abs=1e-3)
    # WITH NOTHING MEASURED THERE IS NO RESIDUAL
    assert header[PRED_CARD] == pytest.approx(I_PX, abs=1e-3)
    assert RESID_CARD not in header


def test_nod_with_sky_lines_in_i_only_writes_a_model_shift_and_both_flexure_cards(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: r HAS NO LINES AND THE ARM HAS NO r-FROM-i PREDICTION, SO THE FLEXURE MODEL SHIFTS r
    parameters = {key: value for key, value in vis_parameters().items() if key != "r-from-i-transfer"}
    monkeypatch.setattr("tests.unit._horne_vis_scene.vis_parameters", lambda: parameters)

    # ACT
    header = _nod_spectrum_header(tmp_path, log, monkeypatch, [build_sky_scene(rHeight=0.0) for _ in range(2)])

    # ASSERT
    assert (header["ESO QC SKY SHIFT O1 SRC"], header["ESO QC SKY SHIFT O4 SRC"]) == ("model", "measured")
    assert _shift_px(header, 1) == pytest.approx(R_PX, abs=1e-3)
    assert header[PRED_CARD] == pytest.approx(I_PX, abs=1e-3)
    assert header[RESID_CARD] == pytest.approx(_shift_px(header, 4) - I_PX, abs=2e-3)
