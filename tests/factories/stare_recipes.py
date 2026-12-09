"""A stare recipe routed to one object frame, and a stub of every collaborator of its ``produce_product`` (DY-2367)."""

from __future__ import annotations

from collections.abc import Sequence
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from astropy import units as u

from soxspipe.commonutils.stack_counts import CountedStack, counts_of_single_frame
from soxspipe.recipes import soxs_stare
from tests.factories.dataframes import qc_table
from tests.factories.frames import synthetic_ccd
from tests.factories.recipe_routes import RouteCollection, empty_products, keyword, route, write_prepared_frame
from tests.factories.settings import pipeline_settings

# THE TECHNIQUE EVERY STARE SCIENCE FRAME IS TAKEN WITH.
STARE_TECHNIQUE = "ECHELLE,SLIT,STARE"
# THE READ NOISE (E-) THE RECIPE HOLDS IN ITS DETECTOR PARAMETERS, AS THE NDSAMPLES LOOKUP LEAVES IT
RECIPE_READ_NOISE = 5.5
# THE STEP OF THE LOG-WAVELENGTH GRID OF THE VIS ARM, WHICH A STACK READS (KM/S PER UNBINNED PIXEL)
LOG_STEP_KMS = 17.83
# THE OBJECT CONTRAST OF A FRAME THAT CLEARLY HOLDS AN OBJECT (DY-2446)
WELL_DETECTED_CONTRAST = 100.0


def stare_recipe(
    log: Any,
    tmpPath: Path,
    *,
    arm: str = "VIS",
    extraRoutes: dict[frozenset[tuple[str, object]], list[str]] | None = None,
    recipeSettings: dict[str, object] | None = None,
    settingsOverrides: dict[str, object] | None = None,
) -> soxs_stare:
    """Return an unconstructed stare recipe routed to one object frame and the calibration tables."""
    objectPath = write_prepared_frame(
        tmpPath / "stare-object.fits",
        seed=500,
        headerOverrides={"DPR_TYPE": "OBJECT", "DPR_TECH": STARE_TECHNIQUE},
    )
    routes = {
        route(DPR_TYPE="OBJECT", DPR_TECH=STARE_TECHNIQUE): [str(objectPath)],
        route(PRO_CATG=f"ORDER_TAB_{arm}"): [str(tmpPath / f"ORDER_TAB_{arm}.fits")],
        route(PRO_CATG=f"DISP_TAB_{arm}"): [str(tmpPath / f"DISP_TAB_{arm}.fits")],
        route(PRO_CATG=f"DISP_IMAGE_{arm}"): [str(tmpPath / f"DISP_IMAGE_{arm}.fits")],
        **(extraRoutes or {}),
    }
    recipe = soxs_stare.__new__(soxs_stare)
    recipe.log = log
    recipe.arm = arm
    recipe.kw = keyword
    recipe.detectorParams = {"ron": RECIPE_READ_NOISE * u.electron, "log-wavelength-step-kms": LOG_STEP_KMS}
    recipe.inputFrames = RouteCollection(routes)
    recipe.recipeName = "soxs-stare"
    recipe.recipeSettings = (
        recipeSettings if recipeSettings is not None else {"use_flat": True, "sky-subtraction": {"subtract_sky": False}}
    )
    recipe.settings = {**pipeline_settings(tmpPath), **(settingsOverrides or {})}
    recipe.generateReponseCurve = False
    recipe.sofName = f"OBJECT_{arm}"
    recipe.startNightDate = "2024-01-02"
    recipe.workspaceRootPath = str(tmpPath)
    recipe.qcDir = str(tmpPath / "qc")
    recipe.filenameTemplate = f"OBJECT_{arm}.fits"
    recipe.debug = False
    recipe.turnOffMP = True
    recipe.qc = qc_table()
    recipe.products = empty_products()
    return recipe


def patch_stare(
    recipe: soxs_stare,
    monkeypatch: pytest.MonkeyPatch,
    tmpPath: Path,
    *,
    detrended: Any = None,
    skyResult: tuple[Any, Any, Any] | None = None,
    traceFallback: bool = False,
    objectContrasts: Sequence[float] | None = None,
) -> dict[str, list[dict[str, object]]]:
    """Stub every collaborator of `produce_product` and return the captured arguments.

    ``objectContrasts`` gives the object contrast of each frame the object test measures, in turn. Default *None*
    gives every frame a contrast well above the threshold (DY-2446).
    """
    captured: dict[str, list[dict[str, object]]] = {
        "stack": [],
        "detrend": [],
        "sky": [],
        "write": [],
        "extractor": [],
        "quicklook": [],
        "cleanUp": [],
        "ascii": [],
        "contrast": [],
    }
    contrasts = iter(objectContrasts) if objectContrasts is not None else None

    def fake_contrast(frame: Any, inputs: object) -> float:
        captured["contrast"].append({"frame": frame, "inputs": inputs})
        return next(contrasts) if contrasts is not None else WELL_DETECTED_CONTRAST

    def fake_stack(**kwargs: object) -> CountedStack:
        result = synthetic_ccd(seed=510, prepared=True)
        captured["stack"].append({**kwargs, "result": result})
        return CountedStack(result, counts_of_single_frame(result))

    def fake_detrend(**kwargs: object) -> Any:
        result = detrended if detrended is not None else synthetic_ccd(seed=511, prepared=True)
        captured["detrend"].append({**kwargs, "result": result})
        return result

    def fake_write(**kwargs: object) -> str:
        path = str(tmpPath / str(kwargs["filename"]))
        captured["write"].append({**kwargs, "path": path})
        return path

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", fake_stack)
    monkeypatch.setattr(recipe, "detrend", fake_detrend)
    monkeypatch.setattr(recipe, "_object_contrast", fake_contrast)
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **_: None)
    monkeypatch.setattr(recipe, "_write", fake_write)
    monkeypatch.setattr(recipe, "report_output", lambda: recipe.qc)
    monkeypatch.setattr(recipe, "clean_up", lambda **kwargs: captured["cleanUp"].append(kwargs))

    class FakeSkySubtractor:
        def __init__(self, **kwargs: object) -> None:
            captured["sky"].append(kwargs)

        def subtract(self) -> tuple[Any, Any, Any, pd.DataFrame, pd.DataFrame]:
            assert skyResult is not None
            return (*skyResult, recipe.qc, recipe.products)

    class FakeExtractor:
        # NO SLIT-EDGE SPILL, MATCHING horne_extraction.slitEdgeOrders
        slitEdgeOrders: list = []
        extractionNotes: list = []
        # NO SKY SHIFTS TO HAND ON, MATCHING horne_extraction.flatPassHandoff BEFORE extract() TUNES (DY-1680)
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO TRACE TABLE, LIKE AN EXTRACTION THAT FOUND NO TRACE: THE RECIPE KEEPS NO 2D SPECTRUM OF IT (DY-2367)
        orderPixelTable = None

        def __init__(self, **kwargs: object) -> None:
            captured["extractor"].append(kwargs)
            self.traceFallback = traceFallback

        def extract(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[int, int], str]:
            spectrum = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]})
            return recipe.qc, recipe.products, spectrum, {"10-11": 11}, str(tmpPath / "extracted.fits")

    stareModule = import_module("soxspipe.recipes.soxs_stare")
    monkeypatch.setattr(stareModule, "subtract_sky", FakeSkySubtractor)
    monkeypatch.setattr(stareModule, "generic_quality_checks", lambda **kwargs: kwargs["qcTable"])
    monkeypatch.setattr(stareModule, "spectroscopic_image_quality_checks", lambda **kwargs: kwargs["qcTable"])
    commonutils = import_module("soxspipe.commonutils")
    monkeypatch.setattr(commonutils, "horne_extraction", FakeExtractor)

    def fake_write_ascii(spectrumPath: str, isFluxCalibrated: bool, products: pd.DataFrame, *_: object) -> pd.DataFrame:
        captured["ascii"].append({"spectrum": spectrumPath, "isFluxCalibrated": isFluxCalibrated})
        return products

    monkeypatch.setattr(
        import_module("soxspipe.commonutils.spectrum_ascii"), "write_ascii_spectrum_product", fake_write_ascii
    )
    # THE FAKE EXTRACTOR WRITES NO SPECTRUM FILE, SO THERE IS NOTHING TO SHIFT. THE SHIFT IS TESTED IN
    # `test_barycentric_final_spectrum.py` (DY-2361)
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.barycentric_correction"),
        "apply_barycentric_correction",
        lambda *_, **__: None,
    )
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **kwargs: captured["quicklook"].append(kwargs))
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (kwargs["products"], str(tmpPath / "merged.pdf")),
    )
    return captured
