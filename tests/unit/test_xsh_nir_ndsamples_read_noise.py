"""The X-Shooter NIR read noise as a function of the up-the-ramp sample count, ESO DET NDSAMPLES (DY-2692).

The table is measured from the raw NIR darks of the X-Shooter test data and stored in the X-Shooter detector
parameters, in the form of the SOXS table (DY-2341). A recipe with no master dark to measure the read noise from looks
the read noise up from the sample count of its own frames. A master dark in the SOF still sets the read noise of a
stare, as before (DY-1581).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.detector_lookup import detector_lookup
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.read_noise import table_read_noise
from soxspipe.commonutils.set_of_files import ImageFileCollection
from soxspipe.recipes import base_recipe, soxs_mdark, soxs_nod, soxs_offset, soxs_stare

pytestmark = pytest.mark.unit

XSH_SETTINGS = {"instrument": "xsh"}
MEASURED_TABLE = {8: 17.91, 10: 16.52, 13: 15.05, 40: 9.74, 91: 7.40, 128: 6.75, 181: 6.29, 361: 5.96, 903: 6.60}
FALLBACK_RON = 6.75
NIR_RAW = {"ESO DET CHIP RON": 0.0}
MASTER_DARK_RON = 9.0
MASTER_DARK_FRAMES = 4


def _write_frame(directory: Path, name: str, cards: dict[str, object]) -> None:
    header = fits.Header()
    header["INSTRUME"] = "XSHOOTER"
    header["HIERARCH ESO SEQ ARM"] = "NIR"
    for key, value in cards.items():
        header[f"HIERARCH {key}"] = value
    directory.mkdir(parents=True, exist_ok=True)
    fits.PrimaryHDU(data=np.zeros((2, 2), dtype=np.float32), header=header).writeto(directory / name)


def _raw(ndsamples: int | None) -> dict[str, object]:
    cards: dict[str, object] = dict(NIR_RAW)
    if ndsamples is not None:
        cards["ESO DET NDSAMPLES"] = ndsamples
    return cards


def _write_scene(directory: Path, ndsamples: int | None, hasMasterDark: bool = False) -> None:
    for index in (1, 2):
        _write_frame(directory, f"raw_{index}.fits", _raw(ndsamples))
    if hasMasterDark:
        masterCards = {
            "ESO PRO CATG": "MASTER_DARK_NIR",
            "ESO QC RAW RON": MASTER_DARK_RON,
            "ESO PRO DATANCOM": MASTER_DARK_FRAMES,
        }
        _write_frame(directory, "master_dark.fits", masterCards)


def _recipe(directory: Path, log: Any, recipeClass: type[base_recipe] = soxs_stare) -> base_recipe:
    kw = keyword_lookup(log=log, settings=XSH_SETTINGS).get
    recipe = recipeClass.__new__(recipeClass)
    recipe.log = log
    recipe.kw = kw
    recipe.arm = "NIR"
    recipe.settings = XSH_SETTINGS
    recipe.inputFrames = ImageFileCollection(
        location=str(directory),
        keywords=[kw("SEQ_ARM"), kw("PRO_CATG"), kw("RON"), kw("CHIP_RON"), kw("DET_NDSAMPLES"), "file"],
    )
    recipe.detectorParams = detector_lookup(log=log, settings=XSH_SETTINGS).get("NIR").copy()
    recipe.workspaceRootPath = str(directory / "no_workspace")
    recipe._report_verification_error = lambda **_: None
    return recipe


def _verify_read_noise(recipe: base_recipe) -> base_recipe:
    recipe._verify_single_readnoise()
    recipe._apply_measured_read_noise()
    return recipe


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def _ron(recipe: base_recipe) -> float:
    return float(recipe.detectorParams["ron"].value)


def test_the_xsh_nir_detector_parameters_hold_the_measured_table_and_the_128_sample_fallback(log: Any) -> None:
    # ARRANGE
    detector = detector_lookup(log=log, settings=XSH_SETTINGS)

    # ACT
    nir = detector.get("NIR")

    # ASSERT
    assert nir["read-noise-by-ndsamples"] == MEASURED_TABLE
    assert nir["ron"] == FALLBACK_RON


@pytest.mark.parametrize("arm", ["UVB", "VIS"])
def test_the_xsh_uvb_and_vis_detector_parameters_have_no_sample_count_table(log: Any, arm: str) -> None:
    # ARRANGE
    detector = detector_lookup(log=log, settings=XSH_SETTINGS)

    # ACT
    parameters = detector.get(arm)

    # ASSERT
    assert "read-noise-by-ndsamples" not in parameters


@pytest.mark.parametrize(("ndsamples", "expected"), sorted(MEASURED_TABLE.items()))
def test_a_stare_recipe_without_a_master_dark_takes_the_table_value_of_its_frames_readout_mode(
    tmp_path: Path, log: Any, ndsamples: int, expected: float
) -> None:
    # ARRANGE
    _write_scene(tmp_path, ndsamples)
    recipe = _recipe(tmp_path, log)

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(expected)
    assert recipe.readNoise.source == "NDSAMPLES table"
    assert _warnings(log) == []


@pytest.mark.parametrize("recipeClass", [soxs_nod, soxs_offset], ids=["nod", "offset"])
def test_a_nodding_recipe_takes_the_table_value_whatever_master_dark_the_sof_names(
    tmp_path: Path, log: Any, recipeClass: type[base_recipe]
) -> None:
    # ARRANGE: A-B REMOVES THE DARK, SO ITS MEASURED NOISE PLAYS NO PART (DY-2335)
    _write_scene(tmp_path, 40, hasMasterDark=True)
    recipe = _recipe(tmp_path, log, recipeClass)

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(MEASURED_TABLE[40])
    assert recipe.readNoise.skyFit == pytest.approx(MEASURED_TABLE[40])


def test_a_stare_recipe_with_a_master_dark_still_takes_the_darks_measured_read_noise(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE TABLE VALUE AT 40 SAMPLES, 9.74 e-, DIFFERS FROM THE DARK'S 9.0 e-
    _write_scene(tmp_path, 40, hasMasterDark=True)
    recipe = _recipe(tmp_path, log)

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(MASTER_DARK_RON)
    assert recipe.readNoise.source == "master dark"


def test_an_unmeasured_sample_count_is_interpolated_in_log_ndsamples_between_the_table_points(
    tmp_path: Path, log: Any
) -> None:
    # ARRANGE: 64 LIES BETWEEN THE 40 AND 91 SAMPLE POINTS
    _write_scene(tmp_path, 64)
    recipe = _recipe(tmp_path, log)

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(table_read_noise(64, MEASURED_TABLE))
    assert MEASURED_TABLE[91] < _ron(recipe) < MEASURED_TABLE[40]


@pytest.mark.parametrize("ndsamples", [2, 1500, None], ids=["below the table", "above the table", "no card"])
def test_a_frame_of_an_unknown_readout_mode_takes_the_fallback_noise_and_warns_with_its_name(
    tmp_path: Path, log: Any, ndsamples: int | None
) -> None:
    # ARRANGE
    _write_scene(tmp_path, ndsamples)
    recipe = _recipe(tmp_path, log)

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(FALLBACK_RON)
    assert recipe.readNoise.source == "detector default"
    assert any("raw_1.fits" in warning for warning in _warnings(log))


def test_an_xsh_nir_recipe_without_a_table_in_its_detector_parameters_keeps_the_nominal_read_noise(
    tmp_path: Path, log: Any
) -> None:
    # ARRANGE: THE NOMINAL VALUE OF A DETECTOR WITH NO TABLE
    _write_scene(tmp_path, 40)
    recipe = _recipe(tmp_path, log)
    recipe.detectorParams = {"ron": 8.0}

    # ACT
    _verify_read_noise(recipe)

    # ASSERT
    assert _ron(recipe) == pytest.approx(8.0)
    assert recipe.readNoise is None


def test_an_xsh_master_dark_ron_is_not_cross_checked_against_the_table(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE CROSS-CHECK IS FOR SOXS ONLY, AND AN X-SHOOTER MASTER DARK MAY CARRY NO SAMPLE COUNT
    recipe = _recipe(tmp_path, log, soxs_mdark)
    header = fits.Header()
    header["HIERARCH ESO DET NDSAMPLES"] = 40

    # ACT
    recipe._cross_check_nir_dark_ron(99.0, header)

    # ASSERT
    assert _warnings(log) == []
