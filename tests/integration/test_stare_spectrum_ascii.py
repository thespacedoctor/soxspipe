"""A stare spectrum is one file that flux calibration replaces, and every ``*SPECTRUM*.fits`` has a ``.txt`` (DY-2627).

A single nod frame reduced in stare mode used to write ``<SOF>_SPECTRUM_A.fits`` (counts) while flux calibration wrote
``<SOF>_SPECTRUM.fits``. The products table, the barycentric correction and the ASCII file followed the counts file.
The extraction, the flux calibration and the finishing half of the stare tail run here for real, with synthetic
orders, so the file names are those a reduction writes.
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

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.spectrum_names import SPECTRUM_ASCII_LABEL, SPECTRUM_TABLE_LABEL
from soxspipe.recipes import soxs_nod, soxs_offset
from soxspipe.recipes.nod_stare_stacking import stack_extraction
from tests.factories import pipeline_settings, product_table, qc_table, synthetic_ccd
from tests.factories.flux_calibration import EXPOSURE_TIME, KEYWORDS, bare_flux_calibration, write_response
from tests.factories.nod_stare_positions import tail_recipe
from tests.integration.test_barycentric_final_spectrum import NOD_NAMES, NOD_ON_NAMES, _science_recipe, _spectrum
from tests.integration.test_merged_spectrum_header import _with_target_list
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration, _construct_extractor

pytestmark = pytest.mark.integration

# THE STEM THE SYNTHETIC EXTRACTION NAMES ITS PRODUCTS WITH
STEM = "SYNTHETIC"
# THE CUMULATIVE OFFSET ALONG THE SLIT OF AN A FRAME OF A NODDING SOF
NOD_A_OFFSET = 3.0


def _assert_every_spectrum_has_an_ascii_file(productDir: Path) -> None:
    """Fail unless each ``*SPECTRUM*.fits`` in ``productDir`` has a ``.txt`` of the same stem beside it."""
    spectra = sorted(productDir.glob("*SPECTRUM*.fits"))
    assert spectra, "the run wrote no spectrum"
    missing = [path.name for path in spectra if not path.with_suffix(".txt").is_file()]
    assert missing == []


def _stare_extractor_of_a_nod_frame(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeName: str, notFlattened: bool = False
) -> Any:
    """Return a Horne extractor of a nod frame (``CUMOFF Y`` set) whose nodding suffix is the real constructor's."""
    constructed, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": NOD_A_OFFSET},
        recipeName=recipeName,
        locationSetIndex=False,
    )
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.recipeName = recipeName
    extractor.filenameTemplate = f"{STEM}.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = constructed.noddingSequence
    extractor.notFlattened = "_NOTFLAT" if notFlattened else ""
    extractor.qc = qc_table()
    return extractor


def _finishing_recipe(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, products: pd.DataFrame) -> Any:
    """Return a stare recipe whose flux calibration is the real one, writing next to the extraction."""
    recipe = tail_recipe(log)
    recipe.recipeName = "soxs-stare"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.productDir = str(tmp_path)
    recipe.products = products
    responsePath = write_response(tmp_path, [500.0, 600.0], [7.0, 8.0])
    # THE RESPONSE FACTORS ARE NOT WHAT IS UNDER TEST, SO THE EXTINCTION IS FLAT
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.toolkit"),
        "extinction_correction_factor",
        lambda wavelengths, path, airmass: 1.0,
    )

    def calibrate(response: str, merged: Any, combined: Any, frames: list[Any]) -> str:
        calibration = bare_flux_calibration(
            log=log,
            settings={},
            responseFunction=response,
            # THE SYNTHETIC MERGE HAS NO ERROR COLUMN, WHICH A SOXS SPECTRUM ALWAYS HAS
            extractedSpectrum=merged.assign(ERR_COUNTS=1.0),
            exptime=EXPOSURE_TIME,
            airmass=1.2,
            extinctionPath="extinction.fits",
            arm="VIS",
            header=fits.Header({"DATE-OBS": recipe.dateObs, "ESO DET BINY": 1}),
            recipeName=recipe.recipeName,
            sofName=STEM,
            productDir=str(tmp_path),
            kw=KEYWORDS.__getitem__,
            qc=recipe.qc,
        )
        filePath, _ = calibration.calibrate()
        return filePath

    monkeypatch.setattr(recipe, "_flux_calibrate_spectrum", calibrate)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda *_: None)
    monkeypatch.setattr(recipe, "_report_unwritten_2d", lambda **_: None)
    monkeypatch.setattr(recipe, "_plot_merged_spectrum_qcs", lambda *_, **__: None)
    recipe.responsePath = responsePath
    return recipe


def _extraction_of(extractionPath: str, merged: pd.DataFrame, joins: dict[str, int]) -> stack_extraction:
    return stack_extraction(
        productPath=extractionPath,
        combinedObject=synthetic_ccd(seed=7, prepared=True),
        mergedSpectrum=merged,
        orderJoins=joins,
        extractionPath=extractionPath,
        responseInputs=None,
        notFlatPath=None,
        notFlatSpectrum=None,
        traceFallback=False,
        slitEdgeSpill=False,
        extractionNotes=[],
    )


def test_a_single_nod_frame_reduced_as_stare_reports_its_calibrated_spectrum_and_the_ascii_file_of_it(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: ONE NOD FRAME (CUMOFF Y SET) UNDER THE STARE RECIPE, AND A RESPONSE CURVE
    extractor = _stare_extractor_of_a_nod_frame(log, tmp_path, monkeypatch, "soxs-stare")
    _, products, merged, joins, extractionPath = extractor.extract()
    recipe = _finishing_recipe(log, tmp_path, monkeypatch, products)
    barycentred: list[str] = []
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda path, **_: barycentred.append(path))

    # ACT
    recipe._finish_extraction(_extraction_of(extractionPath, merged, joins), [], recipe.responsePath)

    # ASSERT: ONE SPECTRUM FILE, CALIBRATED IN PLACE, WITH NO NODDING SUFFIX
    calibrated = f"{tmp_path}/{STEM}_SPECTRUM.fits"
    assert not list(tmp_path.glob("*_SPECTRUM_A*"))
    spectrumRows = recipe.products[recipe.products["product_label"] == SPECTRUM_TABLE_LABEL]
    assert spectrumRows["file_path"].tolist() == [calibrated]
    assert Table.read(calibrated, hdu="SPECTRUM").colnames[:3] == ["WAVE", "FLUX", "ERR"]
    # THE ASCII FILE AND THE BARYCENTRIC CORRECTION BELONG TO THAT CALIBRATED SPECTRUM
    asciiRows = recipe.products[recipe.products["product_label"] == SPECTRUM_ASCII_LABEL]
    assert asciiRows["file_path"].tolist() == [f"{tmp_path}/{STEM}_SPECTRUM.txt"]
    assert asciiRows["product_desc"].tolist() == ["ASCII version of the flux-calibrated extracted spectrum"]
    assert Table.read(f"{tmp_path}/{STEM}_SPECTRUM.txt", format="ascii").colnames[:3] == ["WAVE", "FLUX", "ERR"]
    assert barycentred == [calibrated]
    _assert_every_spectrum_has_an_ascii_file(tmp_path)


def test_the_ascii_file_is_written_after_the_barycentric_shift_of_the_calibrated_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A SCIENCE SPECTRUM WITH A TARGET POSITION, SO THE REAL SHIFT MOVES THE WAVELENGTHS
    extractor = _stare_extractor_of_a_nod_frame(log, tmp_path, monkeypatch, "soxs-stare")
    _, products, merged, joins, extractionPath = extractor.extract()
    recipe = _finishing_recipe(log, tmp_path, monkeypatch, products)
    recipe.settings = pipeline_settings(tmp_path)
    recipe.kw = keyword_lookup(log=log, settings=recipe.settings).get
    _with_target_list(recipe, log, NOD_ON_NAMES)
    topocentric = np.array(merged["WAVE"], dtype=float)

    # ACT
    recipe._finish_extraction(_extraction_of(extractionPath, merged, joins), [], recipe.responsePath)

    # ASSERT: THE FITS WAVELENGTHS MOVED, AND THE ASCII WAVELENGTHS ARE THE SHIFTED ONES IN ANGSTROM
    shifted = np.array(Table.read(f"{tmp_path}/{STEM}_SPECTRUM.fits", hdu="SPECTRUM")["WAVE"], dtype=float)
    asciiWave = np.array(Table.read(f"{tmp_path}/{STEM}_SPECTRUM.txt", format="ascii")["WAVE"], dtype=float)
    assert np.abs(shifted - topocentric).min() > 1e-3
    np.testing.assert_allclose(asciiWave, shifted * 10, atol=0.006)


def test_the_barycentre_and_the_ascii_file_follow_the_calibrated_spectrum_when_it_is_another_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    calls: list[tuple[str, Any]] = []
    monkeypatch.setattr(recipe, "_flux_calibrate_spectrum", lambda *_: "calibrated.fits")
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda path, **_: calls.append(("barycentre", path)))
    monkeypatch.setattr(recipe, "_write_ascii_spectrum", lambda *args: calls.append(("ascii", args)))
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda *_: None)
    monkeypatch.setattr(recipe, "_report_unwritten_2d", lambda **_: None)
    monkeypatch.setattr(recipe, "_plot_merged_spectrum_qcs", lambda *_, **__: None)

    # ACT
    recipe._finish_extraction(_extraction_of("counts.fits", pd.DataFrame(), {}), [], "response.fits")

    # ASSERT
    assert calls == [("barycentre", "calibrated.fits"), ("ascii", ("calibrated.fits", True))]


def test_a_stare_extraction_with_no_response_keeps_the_extracted_spectrum_for_the_barycentre_and_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    calls: list[tuple[str, Any]] = []
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda path, **_: calls.append(("barycentre", path)))
    monkeypatch.setattr(recipe, "_write_ascii_spectrum", lambda *args: calls.append(("ascii", args)))
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda *_: None)
    monkeypatch.setattr(recipe, "_report_unwritten_2d", lambda **_: None)
    monkeypatch.setattr(recipe, "_plot_merged_spectrum_qcs", lambda *_, **__: None)

    # ACT
    recipe._finish_extraction(_extraction_of("counts.fits", pd.DataFrame(), {}), [], False)

    # ASSERT
    assert calls == [("barycentre", "counts.fits"), ("ascii", ("counts.fits", False))]


def test_a_stare_standard_writes_the_ascii_spectrum_of_its_not_flattened_extraction(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A STARE STANDARD'S NOT-FLATTENED PASS FEEDS THE RESPONSE AND IS NEVER FLUX CALIBRATED
    extractor = _stare_extractor_of_a_nod_frame(log, tmp_path, monkeypatch, "soxs-stare-std", notFlattened=True)

    # ACT
    _, products, _, _, extractionPath = extractor.extract()

    # ASSERT: THE FILE HAS NO NODDING SUFFIX, AND IT HAS NO ROW, SO ITS ASCII FILE HAS NONE
    assert extractionPath == f"{tmp_path}/{STEM}_SPECTRUM_NOTFLAT.fits"
    assert (tmp_path / f"{STEM}_SPECTRUM_NOTFLAT.txt").is_file()
    assert SPECTRUM_ASCII_LABEL not in products["product_label"].tolist()
    _assert_every_spectrum_has_an_ascii_file(tmp_path)


@pytest.mark.parametrize("recipeClass", [soxs_nod, soxs_offset])
@pytest.mark.parametrize("isNotFlattened", [False, True])
def test_every_spectrum_a_nod_or_offset_recipe_stacks_has_an_ascii_file(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type, isNotFlattened: bool
) -> None:
    # ARRANGE
    names = NOD_NAMES
    recipe = _science_recipe(recipeClass, tmp_path, log, monkeypatch, names, NOD_ON_NAMES)

    # ACT: THE STACKED NOT-FLATTENED SPECTRUM GETS ITS FILE WITH THE STACK. THE FLATTENED ONE GETS IT AFTER CALIBRATION
    recipe.stack_extractions([_spectrum()], notFlattened=isNotFlattened)
    if not isNotFlattened:
        recipe._write_ascii_spectrum(False)

    # ASSERT
    _assert_every_spectrum_has_an_ascii_file(Path(recipe.productDir))
