"""Only the final science spectrum is shifted to the barycentric frame (DY-2361).

The nod and offset recipes stack their extractions, flux calibrate the stack, then shift it. The stare recipe shifts its
spectrum after flux calibration. A standard star, the spectrum of one stare frame (`_F<n>`) and the `_CYCLES` inspection
spectrum stay topocentric. Every merged spectrum records the velocity of its frames.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils.barycentric_correction import SPEED_OF_LIGHT_KMS
from soxspipe.commonutils.phase3_check_barycentric import MAX_VELOCITY_KMS
from soxspipe.recipes import soxs_nod, soxs_offset, soxs_stare
from tests.factories import pipeline_settings, response_product_fits
from tests.integration.test_merged_spectrum_header import (
    NOD_NAMES,
    OFFSET_NAMES,
    _recipe,
    _spectrum,
    _with_target_list,
)
from tests.integration.test_observing_recipe_orchestration import _route
from tests.integration.test_soxs_nod_reduction_characterization import SINGLE_PAIR, _nod_recipe
from tests.integration.test_soxs_nod_reduction_characterization import _patch as _patch_nod
from tests.integration.test_soxs_offset_reduction_characterization import SINGLE_PAIR as SINGLE_PAIR_OFFSET
from tests.integration.test_soxs_offset_reduction_characterization import _offset_recipe
from tests.integration.test_soxs_offset_reduction_characterization import _patch as _patch_offset
from tests.integration.test_soxs_stare_reduction_characterization import _patch_stare
from tests.integration.test_stare_on_target_frames import _listed_stare

pytestmark = pytest.mark.integration

NOD_ON_NAMES = ["nod-A1.fits", "nod-A2.fits"]
OFFSET_ON_NAMES = ["off-ON1.fits", "off-ON2.fits"]
RECIPE_NAMES = {soxs_nod: "soxs-nod", soxs_offset: "soxs-offset", soxs_stare: "soxs-stare"}
RECIPES = [
    pytest.param(soxs_nod, NOD_NAMES, NOD_ON_NAMES, id="nod"),
    pytest.param(soxs_offset, OFFSET_NAMES, OFFSET_ON_NAMES, id="offset"),
]
# THE STARE RECIPE STACKS THE EXTRACTIONS OF ITS NOD POSITIONS WITH THE SAME MIXIN
ALL_RECIPES = [*RECIPES, pytest.param(soxs_stare, NOD_NAMES, NOD_ON_NAMES, id="stare")]


def _science_recipe(
    recipeClass: type, tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, names: list[str], onNames: list[str]
) -> Any:
    recipe = _with_target_list(_recipe(recipeClass, tmp_path, log, monkeypatch, names), log, onNames)
    recipe.recipeName = RECIPE_NAMES[recipeClass]
    recipe.generateReponseCurve = False
    return recipe


def _wave(filePath: str) -> np.ndarray:
    with fits.open(filePath) as hdus:
        return np.array(hdus["SPECTRUM"].data["WAVE"], dtype=float)


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), RECIPES)
def test_a_stacked_spectrum_is_topocentric_and_records_the_velocity_of_its_frames(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)

    # ACT
    _, filePath = recipe.stack_extractions([_spectrum()])

    # ASSERT: EVERY MERGED SPECTRUM HAS THE CARDS, AND NONE IS SHIFTED UNTIL THE RECIPE SHIFTS IT
    header = fits.getheader(filePath)
    assert header["SPECSYS"] == "TOPOCENT"
    assert abs(header["ESO QC VRAD BARYCOR"]) < MAX_VELOCITY_KMS
    assert "ESO QC VRAD HELICOR" in header


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), RECIPES)
def test_the_final_science_spectrum_has_barycentric_wavelengths_that_match_the_recorded_velocity(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)
    _, filePath = recipe.stack_extractions([_spectrum()])
    topocentric = _wave(filePath)

    # ACT
    recipe._barycentre_science_spectrum()

    # ASSERT: THE WAVELENGTHS MOVED BY EXACTLY v / c, AND THE RECIPE EXPOSES THE VELOCITY IT APPLIED
    header = fits.getheader(filePath)
    velocity = header["ESO QC VRAD BARYCOR"]
    assert header["SPECSYS"] == "BARYCENT"
    assert velocity != 0.0
    np.testing.assert_allclose(_wave(filePath) / topocentric - 1, velocity / SPEED_OF_LIGHT_KMS, atol=1e-14)
    assert recipe.barycentricCorrection.barycentricKms == velocity
    assert recipe.barycentricCorrection.wavelengthFactor == pytest.approx(1 + velocity / SPEED_OF_LIGHT_KMS, abs=1e-15)


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), RECIPES)
def test_a_standard_star_spectrum_stays_topocentric_and_keeps_its_velocity_cards(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)
    recipe.generateReponseCurve = True
    _, filePath = recipe.stack_extractions([_spectrum()])
    topocentric = _wave(filePath)

    # ACT
    recipe._barycentre_science_spectrum()

    # ASSERT
    header = fits.getheader(filePath)
    assert header["SPECSYS"] == "TOPOCENT"
    assert "ESO QC VRAD BARYCOR" in header
    np.testing.assert_array_equal(_wave(filePath), topocentric)
    assert recipe.barycentricCorrection is None


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), RECIPES)
def test_a_standard_star_recipe_name_keeps_the_spectrum_topocentric(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE: THE -std RECIPES ARE STANDARD STARS WHATEVER THE RESPONSE FLAG SAYS
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)
    recipe.recipeName = f"{recipe.recipeName}-std"
    _, filePath = recipe.stack_extractions([_spectrum()])

    # ACT
    recipe._barycentre_science_spectrum()

    # ASSERT
    assert fits.getheader(filePath)["SPECSYS"] == "TOPOCENT"


def test_an_x_shooter_spectrum_is_never_shifted(tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE: X-SHOOTER CODE PATHS STAY AS THEY ARE
    recipe = _science_recipe(soxs_nod, tmp_path, log, monkeypatch, NOD_NAMES, NOD_ON_NAMES)
    _, filePath = recipe.stack_extractions([_spectrum()])
    recipe.settings = pipeline_settings(tmp_path, instrument="xsh")
    topocentric = _wave(filePath)

    # ACT
    recipe._barycentre_science_spectrum()

    # ASSERT
    np.testing.assert_array_equal(_wave(filePath), topocentric)
    assert recipe.barycentricCorrection is None


def test_a_spectrum_with_no_target_position_stays_topocentric_with_no_exposed_velocity(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: NO ON-TARGET FRAME HAS TEL TARG CARDS
    recipe = _science_recipe(soxs_nod, tmp_path, log, monkeypatch, NOD_NAMES, NOD_ON_NAMES)
    recipe.onTargetFrames = tuple(
        entry.__class__(**{**entry.__dict__, "targetRa": None, "targetDec": None}) for entry in recipe.onTargetFrames
    )
    _, filePath = recipe.stack_extractions([_spectrum()])
    topocentric = _wave(filePath)

    # ACT
    recipe._barycentre_science_spectrum()

    # ASSERT
    header = fits.getheader(filePath)
    assert header["SPECSYS"] == "TOPOCENT"
    assert "ESO QC VRAD BARYCOR" not in header
    np.testing.assert_array_equal(_wave(filePath), topocentric)
    assert recipe.barycentricCorrection is None
    assert any("no target position" in message for level, message in log.messages if level == "warning")


# WHERE THE RECIPES SHIFT THE SPECTRUM

NOD_HEADERS = [
    {**SINGLE_PAIR[0], "EXPTIME": 300.0},
    {**SINGLE_PAIR[1], "EXPTIME": 300.0},
]


def _order_spy(recipe: Any, monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> list[Any]:
    """Record every call of the shift, and of the ASCII writer, in the order the recipe makes them."""
    shifted: list[Any] = []

    def shift(spectrumPath: Any = None) -> None:
        calls.append("barycentre")
        shifted.append(spectrumPath)

    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", shift)
    written = recipe._write_ascii_spectrum

    def ascii_spectrum(*args: Any, **kwargs: Any) -> Any:
        calls.append("ascii")
        return written(*args, **kwargs)

    monkeypatch.setattr(recipe, "_write_ascii_spectrum", ascii_spectrum)
    return shifted


def _fake_calibrator(recipe: Any, calls: list[str]) -> type:
    """A flux calibrator that records its calls and overwrites the spectrum table, as the real one does."""

    class FakeFluxCalibrator:
        def __init__(self, **_: object) -> None:
            calls.append("flux_calibrator")

        def calibrate(self) -> tuple[str, pd.DataFrame]:
            calls.append("calibrate")
            filePath = Path(recipe.productDir) / recipe.filenameTemplate.replace(".fits", "_SPECTRUM.fits")
            Table({"WAVE": [500.0], "FLUX": [2.5], "SNR": [9.0]}).write(filePath, overwrite=True)
            return str(filePath), pd.DataFrame(
                {
                    "soxspipe_recipe": [],
                    "product_label": [],
                    "file_name": [],
                    "file_type": [],
                    "obs_date_utc": [],
                    "reduction_date_utc": [],
                    "product_desc": [],
                    "file_path": [],
                    "label": [],
                }
            )

    return FakeFluxCalibrator


def _calibrating_nod_recipe(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Any, list[str]]:
    responsePath = response_product_fits(tmp_path / "RESP_TAB_VIS.fits")
    recipe, _ = _nod_recipe(
        log,
        tmp_path,
        NOD_HEADERS,
        extraRoutes={_route(PRO_CATG="RESP_TAB_VIS"): [str(responsePath)]},
    )
    recipe.detectorParams = {"extinction": "extinction.dat"}
    calls, _ = _patch_nod(recipe, monkeypatch, tmp_path)

    monkeypatch.setattr(
        import_module("soxspipe.commonutils.flux_calibration"), "flux_calibration", _fake_calibrator(recipe, calls)
    )
    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_nod"), "get_calibrations_path", lambda **_: "/cal")
    return recipe, calls


def test_the_nod_recipe_shifts_the_spectrum_after_flux_calibration_and_before_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _calibrating_nod_recipe(log, tmp_path, monkeypatch)
    shifted = _order_spy(recipe, monkeypatch, calls)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(shifted) == 1
    assert calls[calls.index("calibrate") + 1 : calls.index("calibrate") + 3] == ["barycentre", "ascii"]


def test_the_nod_recipe_shifts_a_spectrum_that_has_no_flux_calibration_too(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: NO RESPONSE TABLE, SO THE FINAL SCIENCE SPECTRUM IS IN COUNTS
    recipe, _ = _nod_recipe(log, tmp_path, NOD_HEADERS)
    calls, _ = _patch_nod(recipe, monkeypatch, tmp_path)
    shifted = _order_spy(recipe, monkeypatch, calls)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(shifted) == 1
    assert calls.index("stack_extractions") < calls.index("barycentre") < calls.index("ascii")


def test_the_offset_recipe_shifts_the_spectrum_after_flux_calibration_and_before_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    responsePath = response_product_fits(tmp_path / "RESP_TAB_VIS.fits")
    recipe, _ = _offset_recipe(
        log,
        tmp_path,
        SINGLE_PAIR_OFFSET,
        extraRoutes={_route(PRO_CATG="RESP_TAB_VIS"): [str(responsePath)]},
    )
    recipe.detectorParams = {"extinction": "extinction.dat"}
    calls, _ = _patch_offset(recipe, monkeypatch, tmp_path)

    monkeypatch.setattr(
        import_module("soxspipe.commonutils.flux_calibration"), "flux_calibration", _fake_calibrator(recipe, calls)
    )
    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_offset"), "get_calibrations_path", lambda **_: "/cal")
    shifted = _order_spy(recipe, monkeypatch, calls)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(shifted) == 1
    assert calls[calls.index("calibrate") + 1 : calls.index("calibrate") + 3] == ["barycentre", "ascii"]


def test_the_nod_cycle_inspection_pass_does_not_shift_its_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _nod_recipe(log, tmp_path, NOD_HEADERS)
    _patch_nod(recipe, monkeypatch, tmp_path)
    calls: list[str] = []
    shifted = _order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_reduce_each_nodding_cycle", lambda *_, **__: (pd.DataFrame(), {}))
    monkeypatch.setattr(recipe, "_write_ascii_spectrum", lambda *_: None)
    monkeypatch.setattr(recipe, "_plot_nod_stacked_spectrum_qcs", lambda *_: None)
    monkeypatch.setattr(recipe, "report_output", lambda: pd.DataFrame())

    # ACT
    recipe._inspect_each_cycle(([], [], [], []), "order.fits", False)

    # ASSERT
    assert shifted == []


# STARE


def _stare_shift_spy(recipe: Any, monkeypatch: pytest.MonkeyPatch) -> tuple[list[Any], list[str]]:
    shifted: list[Any] = []
    calls: list[str] = []

    def shift(spectrumPath: Any = None, *, isFinal: bool = True) -> None:
        calls.append("barycentre")
        shifted.append((spectrumPath, isFinal))

    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", shift)
    written = recipe._write_ascii_spectrum

    def ascii_spectrum(*args: Any, **kwargs: Any) -> Any:
        calls.append("ascii")
        return written(*args, **kwargs)

    monkeypatch.setattr(recipe, "_write_ascii_spectrum", ascii_spectrum)
    return shifted, calls


def test_the_stare_recipe_shifts_the_stacked_spectrum_before_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = _listed_stare(log, tmp_path, count=2)
    _patch_stare(recipe, monkeypatch, tmp_path)
    shifted, calls = _stare_shift_spy(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT: THE SHIFT TAKES THE PATH OF THE SPECTRUM THE EXTRACTION WROTE
    assert shifted == [(str(tmp_path / "extracted.fits"), True)]
    assert calls == ["barycentre", "ascii"]


def _applied_shifts(monkeypatch: pytest.MonkeyPatch) -> list[Any]:
    """Replace the shift itself with a recorder, so a test sees which spectra reach it."""
    applied: list[Any] = []
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.barycentric_correction"),
        "apply_barycentric_correction",
        lambda filePath, *_, **__: applied.append(filePath),
    )
    return applied


def test_the_stacked_stare_spectrum_reaches_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = _listed_stare(log, tmp_path, count=2)
    _patch_stare(recipe, monkeypatch, tmp_path)
    applied = _applied_shifts(monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert applied == [str(tmp_path / "extracted.fits")]


def test_the_spectrum_of_a_stare_frame_extracted_on_its_own_does_not_reach_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: WITH STACKING OFF EACH FRAME GIVES A `_F<n>` SPECTRUM
    recipe = _listed_stare(log, tmp_path, count=2, **{"stack_before_extraction": False})
    _patch_stare(recipe, monkeypatch, tmp_path)
    applied = _applied_shifts(monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert applied == []


def test_the_stare_recipe_leaves_the_spectrum_of_a_standard_star_topocentric(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = _listed_stare(log, tmp_path, count=2, dprType="STD,FLUX")
    recipe.generateReponseCurve = True
    _patch_stare(recipe, monkeypatch, tmp_path)
    monkeypatch.setattr(recipe, "_build_response", lambda *_: False)
    applied = _applied_shifts(monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT: THE RECIPE'S OWN SHIFT RUNS, AND IT NEVER REACHES THE FILE OF A STANDARD
    assert applied == []
    assert recipe.barycentricCorrection is None


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), ALL_RECIPES)
def test_a_spectrum_that_is_not_final_stays_topocentric_in_nod_offset_and_stare(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)
    _, filePath = recipe.stack_extractions([_spectrum()])
    topocentric = _wave(filePath)

    # ACT
    recipe._barycentre_science_spectrum(isFinal=False)

    # ASSERT
    assert fits.getheader(filePath)["SPECSYS"] == "TOPOCENT"
    np.testing.assert_array_equal(_wave(filePath), topocentric)
    assert recipe.barycentricCorrection is None


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), RECIPES)
def test_the_not_flattened_spectrum_of_a_standard_is_topocentric_and_has_the_velocity_cards(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, onNames)
    recipe.generateReponseCurve = True

    # ACT
    _, filePath = recipe.stack_extractions([_spectrum()], notFlattened=True)

    # ASSERT: DY-2303: EVERY MERGED SPECTRUM WRITES SPECSYS
    header = fits.getheader(filePath)
    assert filePath.endswith("_SPECTRUM_NOTFLAT.fits")
    assert header["SPECSYS"] == "TOPOCENT"
    assert abs(header["ESO QC VRAD BARYCOR"]) < MAX_VELOCITY_KMS
    assert "ESO QC VRAD HELICOR" in header


@pytest.mark.parametrize(("recipeClass", "names", "onNames"), ALL_RECIPES)
def test_nod_offset_and_stare_shift_a_science_spectrum_and_leave_a_standard_topocentric(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, names: list[str], onNames: list[str]
) -> None:
    # ARRANGE: ONE SCIENCE SPECTRUM AND ONE STANDARD-STAR SPECTRUM, WRITTEN BY THE SAME RECIPE CLASS
    for folder in ("science", "standard"):
        (tmp_path / folder).mkdir()
    science = _science_recipe(recipeClass, tmp_path / "science", log, monkeypatch, names, onNames)
    standard = _science_recipe(recipeClass, tmp_path / "standard", log, monkeypatch, names, onNames)
    standard.generateReponseCurve = True
    paths = {}
    for label, recipe in (("science", science), ("standard", standard)):
        _, paths[label] = recipe.stack_extractions([_spectrum()])
    unshifted = {label: _wave(path) for label, path in paths.items()}

    # ACT
    science._barycentre_science_spectrum()
    standard._barycentre_science_spectrum()

    # ASSERT
    assert fits.getheader(paths["science"])["SPECSYS"] == "BARYCENT"
    assert not np.array_equal(_wave(paths["science"]), unshifted["science"])
    assert fits.getheader(paths["standard"])["SPECSYS"] == "TOPOCENT"
    np.testing.assert_array_equal(_wave(paths["standard"]), unshifted["standard"])
