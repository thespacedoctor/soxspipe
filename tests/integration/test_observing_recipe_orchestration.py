"""Observing-recipe orchestration contracts with science isolated."""

from __future__ import annotations

import inspect
import re
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.offset_frames import OffsetClassificationError
from soxspipe.recipes import soxs_nod, soxs_offset, soxs_stare
from soxspipe.recipes.soxs_offset import STACKED_LOCATION_SET
from tests.factories import (
    grid_point_nm,
    pipeline_settings,
    qc_row,
    qc_table,
    response_product_fits,
    synthetic_ccd,
)
from tests.factories.bare_recipes import bare_recipe
from tests.factories.offset_frames import fixed_sky_run
from tests.factories.recipe_routes import RouteCollection
from tests.factories.recipe_routes import empty_products as _empty_products
from tests.factories.recipe_routes import keyword as _keyword
from tests.factories.recipe_routes import route as _route
from tests.factories.recipe_routes import write_prepared_frame as _write_prepared_frame
from tests.factories.stacks import counted_stack

pytestmark = pytest.mark.integration


@pytest.fixture(autouse=True)
def stubbed_ascii_spectrum(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep the ASCII writer off the synthetic extraction paths, which name no FITS file on disk."""
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.spectrum_ascii"),
        "write_ascii_spectrum_product",
        lambda spectrumPath, isFluxCalibrated, products, *_: products,
    )


@pytest.fixture(autouse=True)
def stacked_frames_untested(monkeypatch: pytest.MonkeyPatch) -> None:
    """Stack every frame without the object test, which these harnesses do not stub (see test_stare_empty_frames)."""
    monkeypatch.setattr(
        soxs_stare, "_leave_out_frames_with_no_object", lambda self, frames, rawFrames: (list(frames), rawFrames)
    )


def _spectrum_product(products: pd.DataFrame, path: Path) -> pd.DataFrame:
    row = {
        "soxspipe_recipe": "observing-recipe",
        "product_label": "MERGED_SPECTRUM",
        "file_name": path.name,
        "file_type": "FITS",
        "obs_date_utc": "2024-01-02T03:04:05.678",
        "reduction_date_utc": "2024-01-02T04:05:06.789",
        "product_desc": "Synthetic merged spectrum",
        "file_path": str(path),
        "label": "PROD",
    }
    return pd.concat([products, pd.DataFrame([row])], ignore_index=True)


def _nodding_recipe(
    recipeClass: type,
    *,
    log: Any,
    tmp_path: Path,
    objectPaths: list[Path],
    technique: str,
) -> Any:
    routes = {
        _route(DPR_TYPE="OBJECT", DPR_TECH=technique): [str(path) for path in objectPaths],
        _route(PRO_CATG="ORDER_TAB_VIS"): [str(tmp_path / "ORDER_TAB_VIS.fits")],
        _route(PRO_CATG="DISP_TAB_VIS"): [str(tmp_path / "DISP_TAB_VIS.fits")],
        _route(PRO_CATG="DISP_IMAGE_VIS"): [str(tmp_path / "DISP_IMAGE_VIS.fits")],
    }
    return bare_recipe(
        recipeClass,
        log,
        arm="VIS",
        inst="soxs",
        kw=_keyword,
        detectorParams={"ron": 3.0},
        inputFrames=RouteCollection(routes),
        recipeName="soxs-offset" if "OFFSET" in technique else "soxs-nod",
        recipeSettings={"use_flat": False},
        settings=pipeline_settings(tmp_path),
        generateReponseCurve=False,
        sofName="OBJECT_VIS",
        startNightDate="2024-01-02",
        productDir=str(tmp_path),
        qcDir=str(tmp_path / "qc"),
        filenameTemplate="OBJECT_VIS.fits",
        dateObs="2024-01-02T03:04:05.678",
        qc=qc_table(),
        products=_empty_products(),
        # produce_product SETS THIS FROM THE RAW FRAMES; FALSE LETS THE EXTRACTOR USE ITS OWN FRAME HEADER
        scienceHeaders=False,
    )


def _record_nodding_passes(recipe: Any, monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> dict[str, list[Any]]:
    """Wrap the stubbed collaborators so each call records the SOF name it ran under (DY-1723).

    Call this after `_patch_nodding_collaborators`. Every pass reports its own QC row, and each stacked extraction
    returns a path named after the SOF, so two passes that shared a name would also share a product path.
    """
    seen: dict[str, list[Any]] = {
        "extract": [],
        "stack": [],
        "report": [],
        "cleanUpSofs": [],
        "cleanUpTemplates": [],
        "notesAtPlot": [],
    }
    extract = recipe.process_single_ab_nodding_cycle
    stack = recipe.stack_extractions
    plot = import_module("soxspipe.commonutils.toolkit").plot_merged_spectrum_qc
    cleanUp = recipe.clean_up

    def recording_extract(**kwargs: object) -> Any:
        seen["extract"].append((recipe.sofName, kwargs["locationSetIndex"], kwargs.get("notFlattened", False)))
        if not recipe.sofName.endswith("_CYCLES"):
            recipe.extractionNotes = ("note from the stacked pass",)
        return extract(**kwargs)

    def recording_stack(*args: object, **kwargs: object) -> tuple[Any, str]:
        seen["stack"].append(recipe.sofName)
        stacked, _ = stack(*args, **kwargs)
        return stacked, str(tmpPath / f"{recipe.sofName}_SPECTRUM.fits")

    def recording_report() -> pd.DataFrame:
        seen["report"].append(recipe.sofName)
        return pd.DataFrame({"qc_name": ["QC"], "sof_name": [f"{recipe.sofName}.sof"], "qc_flag": ["pass"]})

    def recording_plot(**kwargs: object) -> Any:
        seen["notesAtPlot"].append(kwargs["extractionNotes"])
        return plot(**kwargs)

    def recording_clean_up(**kwargs: object) -> None:
        seen["cleanUpSofs"].append(sorted(recipe.qc["sof_name"]) if "sof_name" in recipe.qc else None)
        seen["cleanUpTemplates"].append(recipe.sofName)
        cleanUp(**kwargs)

    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", recording_extract)
    monkeypatch.setattr(recipe, "stack_extractions", recording_stack)
    monkeypatch.setattr(recipe, "report_output", recording_report)
    monkeypatch.setattr(recipe, "clean_up", recording_clean_up)
    monkeypatch.setattr(import_module("soxspipe.commonutils.toolkit"), "plot_merged_spectrum_qc", recording_plot)
    return seen


def _patch_nodding_collaborators(
    recipe: Any,
    *,
    monkeypatch: pytest.MonkeyPatch,
    plotPath: Path,
    extractionPath: Path,
    alignFallbackCount: int = 0,
) -> tuple[list[str], dict[str, list[dict[str, object]]], pd.DataFrame]:
    calls: list[str] = []
    captured: dict[str, list[dict[str, object]]] = {
        "stack": [],
        "keywords": [],
        "extract_cycle": [],
        "stack_extractions": [],
        "plot": [],
        "clean_up": [],
        "align": [],
        "align_plot": [],
        "ascii": [],
    }
    spectrum = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]})
    extractionQc = qc_row(
        recipeName=recipe.recipeName,
        name="EXTRACTED ORDER COUNT",
        value=2,
        unit="count",
        comment="Synthetic extracted-order count",
    )

    def fake_stack(**kwargs: object) -> Any:
        calls.append("stack")
        captured["stack"].append(kwargs)
        return kwargs["frames"][0].copy()

    monkeypatch.setattr(
        recipe,
        "clip_and_stack_with_counts",
        counted_stack(fake_stack),
    )

    def fake_keywords(**kwargs: object) -> None:
        calls.append("keywords")
        captured["keywords"].append(kwargs)

    monkeypatch.setattr(
        recipe,
        "update_fits_keywords",
        fake_keywords,
    )

    def fake_extract_cycle(
        **kwargs: object,
    ) -> tuple[pd.DataFrame, pd.DataFrame, dict[int, int]]:
        calls.append("extract_cycle")
        captured["extract_cycle"].append(kwargs)
        recipe.qc = pd.concat([recipe.qc, extractionQc], ignore_index=True)
        return spectrum.copy(), spectrum.copy(), {"10-11": 11}

    monkeypatch.setattr(
        recipe,
        "process_single_ab_nodding_cycle",
        fake_extract_cycle,
    )

    def fake_stack_extractions(*args: object, **kwargs: object) -> tuple[pd.DataFrame, str]:
        calls.append("stack_extractions")
        captured["stack_extractions"].append({"args": args, **kwargs})
        return spectrum.copy(), str(extractionPath)

    monkeypatch.setattr(
        recipe,
        "stack_extractions",
        fake_stack_extractions,
    )

    def fake_write_ascii(spectrumPath: str, isFluxCalibrated: bool, products: pd.DataFrame, *_: object) -> pd.DataFrame:
        # THE CALLS SO FAR ARE KEPT APART, SO THE SEQUENCE OTHER TESTS PIN DOES NOT GAIN AN ENTRY
        captured["ascii"].append(
            {"spectrum": spectrumPath, "isFluxCalibrated": isFluxCalibrated, "callsBefore": list(calls)}
        )
        return products

    monkeypatch.setattr(
        import_module("soxspipe.commonutils.spectrum_ascii"), "write_ascii_spectrum_product", fake_write_ascii
    )
    slitAlignment = import_module("soxspipe.commonutils.slit_alignment")
    alignmentQc = import_module("soxspipe.commonutils.slit_alignment_qc")
    # THE FAKES BIND THEIR ARGUMENTS TO THE REAL SIGNATURES, SO A WRONG KEYWORD FAILS HERE AND NOT ONLY ON REAL DATA
    alignSignature = inspect.signature(slitAlignment.align_frame_groups_along_slit)
    plotSignature = inspect.signature(alignmentQc.plot_slit_alignment_qc)

    def fake_align(**kwargs: object) -> list[Any]:
        alignSignature.bind(**kwargs)
        results = []
        for group in kwargs["groups"]:
            captured["align"].append(
                {
                    **{key: value for key, value in kwargs.items() if key != "groups"},
                    "frames": list(group.frames),
                    "partnerFrames": list(group.partnerFrames),
                    "frameNames": group.frameNames,
                }
            )
            for index, frame in enumerate(group.frames):
                group.frames[index] = frame.copy()
                group.frames[index].header["ALIGNED"] = True
            shifts = pd.DataFrame(
                {
                    "frame": group.frameNames,
                    "mjd": [frame.header.get("MJD-OBS", 0.0) for frame in group.frames],
                    "order": -1,
                    "position_arcsec": float("nan"),
                    "shift_arcsec": 0.0,
                    "is_fallback": False,
                    "is_reference": False,
                }
            )
            results.append(slitAlignment.slit_alignment_result(tuple(group.frames), shifts, alignFallbackCount))
        return results

    monkeypatch.setattr(slitAlignment, "align_frame_groups_along_slit", fake_align)

    def fake_align_plot(**kwargs: object) -> str:
        plotSignature.bind(**kwargs)
        captured["align_plot"].append(kwargs)
        return str(kwargs["filePath"])

    monkeypatch.setattr(alignmentQc, "plot_slit_alignment_qc", fake_align_plot)
    monkeypatch.setattr(
        recipe,
        "report_output",
        lambda: calls.append("report") or recipe.qc,
    )
    monkeypatch.setattr(
        recipe,
        "clean_up",
        lambda **kwargs: (
            calls.append("clean_up"),
            captured["clean_up"].append(kwargs),
        )[-1],
    )

    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **kwargs: None)

    def fake_plot(**kwargs: object) -> tuple[pd.DataFrame, str]:
        calls.append("plot")
        captured["plot"].append(kwargs)
        return _spectrum_product(kwargs["products"], plotPath), str(plotPath)

    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        fake_plot,
    )
    return calls, captured, extractionQc


def _assert_merged_product(products: pd.DataFrame, plotPath: Path) -> None:
    """Assert the complete stable merged-spectrum product contract."""
    assert products.iloc[-1].to_dict() == {
        "soxspipe_recipe": "observing-recipe",
        "product_label": "MERGED_SPECTRUM",
        "file_name": plotPath.name,
        "file_type": "FITS",
        "obs_date_utc": "2024-01-02T03:04:05.678",
        "reduction_date_utc": "2024-01-02T04:05:06.789",
        "product_desc": "Synthetic merged spectrum",
        "file_path": str(plotPath),
        "label": "PROD",
    }


def test_nod_cycle_extracts_both_difference_frames_without_flattening(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """An AB cycle preserves its two directional difference-spectrum contracts."""
    import soxspipe.commonutils as commonutils

    nod_module = import_module("soxspipe.recipes.soxs_nod")

    recipe = bare_recipe(
        soxs_nod,
        log,
        detectorParams={"ron": 3.0},
        recipeName="soxs-nod",
        sofName="SYNTHETIC",
        qc=qc_table().iloc[0:0].copy(),
        products=_empty_products(),
        settings={"instrument": "soxs"},
        recipeSettings={"save_single_frame_extractions": False},
        twoDMap="two-d-map.fits",
        dispMap="dispersion-map.fits",
        startNightDate="2024-01-02",
        arm="VIS",
        kw=_keyword,
        productDir=str(tmp_path),
    )
    # produce_product SETS THIS FROM THE RAW FRAMES; FALSE LETS THE EXTRACTOR USE ITS OWN FRAME HEADER
    recipe.scienceHeaders = False
    calls: list[dict[str, object]] = []

    class Extractor:
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        slitEdgeOrders: list = []

        def __init__(self, **kwargs: object) -> None:
            calls.append(kwargs)

        def extract(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[int, int], str]:
            spectrum = pd.DataFrame({"WAVE": [500.0], "FLUX": [1.0]})
            return recipe.qc, recipe.products, spectrum, {"10-11": 1}, "extraction.fits"

    monkeypatch.setattr(commonutils, "horne_extraction", Extractor)
    monkeypatch.setattr(
        nod_module,
        "generic_quality_checks",
        lambda **kwargs: kwargs["qcTable"],
    )
    monkeypatch.setattr(
        nod_module,
        "spectroscopic_image_quality_checks",
        lambda **kwargs: kwargs["qcTable"],
    )
    aFrame = synthetic_ccd(shape=(3, 3), seed=11, prepared=True)
    bFrame = synthetic_ccd(shape=(3, 3), seed=12, prepared=True)

    spectrumA, spectrumB, joins = recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=1,
        orderTablePath="orders.fits",
        notFlattened=True,
    )

    assert len(calls) == 2
    # A NOD DIFFERENCE HAS NO SKY MODEL, SO THE MERGED SPECTRUM CARRIES NO SKY_COUNTS COLUMN (DY-1361)
    assert [call["carrySkyCounts"] for call in calls] == [False, False]
    assert calls[0]["skySubtractedFrame"].data[0, 0] == pytest.approx(aFrame.data[0, 0] - bFrame.data[0, 0])
    assert calls[1]["skySubtractedFrame"].data[0, 0] == pytest.approx(bFrame.data[0, 0] - aFrame.data[0, 0])
    assert spectrumA["WAVE"].tolist() == [500.0]
    assert spectrumB["WAVE"].tolist() == [500.0]
    assert joins == {"10-11": 1}


def test_nod_stack_extractions_writes_the_merged_fits_and_leaves_the_ascii_to_the_recipe(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Merged AB spectra retain their median flux, SNR, and product records."""
    from astropy import units as u
    from astropy.io import fits

    from soxspipe.commonutils import toolkit

    recipe = bare_recipe(
        soxs_nod,
        log,
        arm="VIS",
        detectorParams={"ron": 3.0, "log-wavelength-step-kms": 17.83},
        recipeName="soxs-nod",
        sofName="SYNTHETIC",
        settings=pipeline_settings(tmp_path),
        productDir=str(tmp_path),
        qc=qc_table().iloc[0:0].copy(),
        products=_empty_products(),
        masterHeaderFrame=synthetic_ccd(shape=(3, 3), prepared=True),
        update_fits_keywords=lambda **_: None,
    )
    monkeypatch.setattr(
        toolkit,
        "add_snr_efficiency_qcs",
        lambda **kwargs: kwargs["qcTable"],
    )
    first = pd.DataFrame(
        {
            "WAVE": [grid_point_nm(500.12344) * u.nm, grid_point_nm(501.0) * u.nm],
            "FLUX_COUNTS": [9.0, 16.0],
            "ERR_COUNTS": [3.0, 2.0],
            "FLUX_DENSITY_COUNTS": [1.0, 2.0],
        }
    )
    second = pd.DataFrame(
        {
            "WAVE": [grid_point_nm(500.12345) * u.nm, grid_point_nm(501.0) * u.nm],
            "FLUX_COUNTS": [15.0, 20.0],
            "ERR_COUNTS": [3.0, 2.0],
            "FLUX_DENSITY_COUNTS": [3.0, 4.0],
        }
    )

    stacked, fitsPath = recipe.stack_extractions([first, second], orderJoins={"10-11": 1})

    assert Path(fitsPath).is_file()
    assert not Path(fitsPath.replace(".fits", ".txt")).exists()
    assert stacked["FLUX_COUNTS"].tolist() == [12.0, 18.0]
    # TWO SPECTRA: THE VARIANCE IS SUM(VAR) / 4, SO SNR IS 12 / SQRT(4.5) AND 18 / SQRT(2) (DY-1675)
    assert stacked["SNR"].tolist() == [5.66, 12.73]
    assert recipe.products["product_label"].tolist() == ["SPECTRUM_TABLE"]
    with fits.open(fitsPath) as hdus:
        assert hdus[0].header["ESO PRO CATG"] == "SCI_SLIT_FLUX_VIS"


def test_nod_success_records_qc_and_characterizes_none_product_path(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A balanced AB pair records QC while retaining the legacy None path."""
    frameA = _write_prepared_frame(
        tmp_path / "nod-a.fits",
        seed=41,
        headerOverrides={"ESO SEQ CUMOFF Y": 3.0},
    )
    frameB = _write_prepared_frame(
        tmp_path / "nod-b.fits",
        seed=42,
        headerOverrides={"ESO SEQ CUMOFF Y": -3.0},
    )
    recipe = _nodding_recipe(
        soxs_nod,
        log=log,
        tmp_path=tmp_path,
        objectPaths=[frameA, frameB],
        technique="ECHELLE,SLIT,NODDING",
    )
    originalQc = recipe.qc.copy(deep=True)
    plotPath = tmp_path / "OBJECT_VIS_MERGED_QC.pdf"
    calls, captured, extractionQc = _patch_nodding_collaborators(
        recipe,
        monkeypatch=monkeypatch,
        plotPath=plotPath,
        extractionPath=tmp_path / "OBJECT_VIS_EXTRACTED.fits",
    )

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath is None
    expectedQc = pd.concat([originalQc, extractionQc], ignore_index=True)
    isAlignQc = returnedQc["qc_name"] == "SLIT ALIGN FALLBACK NUM"
    assert returnedQc.loc[isAlignQc, "qc_value"].tolist() == [0]
    # THE ALIGNMENT STUB REPORTS NO OBJECT POSITION, SO THE PAIR IS NOT COMBINED AND NO SHIFT IS MEDIAN-FILLED (DY-1674)
    isCombineQc = returnedQc["qc_name"].isin(["NOD COMBINED", "NOD COMBINE FALLBACK NUM"])
    assert dict(zip(returnedQc.loc[isCombineQc, "qc_name"], returnedQc.loc[isCombineQc, "qc_value"], strict=True)) == {
        "NOD COMBINED": 0,
        "NOD COMBINE FALLBACK NUM": 0,
    }
    # BOTH NOD POSITIONS FOUND A TRACE, SO THE OBJECT WAS DETECTED IN EVERY FRAME (DY-2727)
    isObjectQc = returnedQc["qc_name"].isin(["OBJECT DETECTED", "N FRAMES NO OBJECT"])
    assert dict(zip(returnedQc.loc[isObjectQc, "qc_name"], returnedQc.loc[isObjectQc, "qc_value"], strict=True)) == {
        "OBJECT DETECTED": 1,
        "N FRAMES NO OBJECT": 0,
    }
    pd.testing.assert_frame_equal(
        returnedQc.loc[~isAlignQc & ~isCombineQc & ~isObjectQc].reset_index(drop=True), expectedQc, check_dtype=False
    )
    _assert_merged_product(recipe.products, plotPath)
    assert calls == [
        "stack",
        "stack",
        "keywords",
        "keywords",
        "extract_cycle",
        "stack_extractions",
        "plot",
        "report",
        "clean_up",
    ]
    assert [entry["recipe"] for entry in captured["stack"]] == [
        "soxs_nod",
        "soxs_nod",
    ]
    assert captured["stack"][0]["frames"][0].header["ESO SEQ CUMOFF Y"] == 3.0
    assert captured["stack"][1]["frames"][0].header["ESO SEQ CUMOFF Y"] == -3.0
    extractArgs = captured["extract_cycle"][0]
    assert extractArgs["aFrame"] is captured["keywords"][0]["frame"]
    assert extractArgs["bFrame"] is captured["keywords"][1]["frame"]
    assert extractArgs["locationSetIndex"] == 1
    assert extractArgs["orderTablePath"] == str(tmp_path / "ORDER_TAB_VIS.fits")
    assert extractArgs["masterFlat"] is False
    plotArgs = captured["plot"][0]
    assert plotArgs["filenameTemplate"] == "OBJECT_VIS.fits"
    assert plotArgs["settings"] is recipe.settings
    assert plotArgs["qcTable"] is recipe.qc
    assert captured["clean_up"] == [{"forceFail": False}]


def test_offset_success_returns_extraction_and_records_qc(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A balanced ON/OFF pair returns its path and complete extraction QC."""
    onHeader, offHeader = fixed_sky_run([(0.0, 0.0), (20.0, 20.0)])
    frameOn = _write_prepared_frame(tmp_path / "offset-on.fits", seed=43, headerOverrides=onHeader)
    frameOff = _write_prepared_frame(tmp_path / "offset-off.fits", seed=44, headerOverrides=offHeader)
    recipe = _nodding_recipe(
        soxs_offset,
        log=log,
        tmp_path=tmp_path,
        objectPaths=[frameOn, frameOff],
        technique="ECHELLE,SLIT,OFFSET",
    )
    originalQc = recipe.qc.copy(deep=True)
    extractionPath = tmp_path / "OBJECT_VIS_EXTRACTED.fits"
    plotPath = tmp_path / "OBJECT_VIS_MERGED_QC.pdf"
    calls, captured, extractionQc = _patch_nodding_collaborators(
        recipe,
        monkeypatch=monkeypatch,
        plotPath=plotPath,
        extractionPath=extractionPath,
    )

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == str(extractionPath)
    expectedQc = pd.concat([originalQc, extractionQc], ignore_index=True)
    isAlignQc = returnedQc["qc_name"] == "SLIT ALIGN FALLBACK NUM"
    assert returnedQc.loc[isAlignQc, "qc_value"].tolist() == [0]
    # THE ON-OFF PAIR FOUND A TRACE, SO THE OBJECT WAS DETECTED IN EVERY ON FRAME (DY-2746)
    isObjectQc = returnedQc["qc_name"].isin(["OBJECT DETECTED", "N FRAMES NO OBJECT"])
    assert dict(zip(returnedQc.loc[isObjectQc, "qc_name"], returnedQc.loc[isObjectQc, "qc_value"], strict=True)) == {
        "OBJECT DETECTED": 1,
        "N FRAMES NO OBJECT": 0,
    }
    pd.testing.assert_frame_equal(
        returnedQc.loc[~isAlignQc & ~isObjectQc].reset_index(drop=True), expectedQc, check_dtype=False
    )
    _assert_merged_product(recipe.products, plotPath)
    assert calls == [
        "stack",
        "stack",
        "keywords",
        "keywords",
        "extract_cycle",
        "stack_extractions",
        "plot",
        "report",
        "clean_up",
    ]
    assert [entry["recipe"] for entry in captured["stack"]] == [
        "soxs_offset",
        "soxs_offset",
    ]
    assert captured["stack"][0]["frames"][0].header["ESO TPL EXPNO"] == 1
    assert captured["stack"][1]["frames"][0].header["ESO TPL EXPNO"] == 2
    extractArgs = captured["extract_cycle"][0]
    assert extractArgs["aFrame"] is captured["keywords"][0]["frame"]
    assert extractArgs["bFrame"] is captured["keywords"][1]["frame"]
    assert extractArgs["locationSetIndex"] == STACKED_LOCATION_SET
    assert extractArgs["orderTablePath"] == str(tmp_path / "ORDER_TAB_VIS.fits")
    assert extractArgs["masterFlat"] is False
    stackArgs = captured["stack_extractions"][0]
    assert len(stackArgs["args"][0]) == 1
    assert stackArgs["orderJoins"] == {"10-11": 11}
    plotArgs = captured["plot"][0]
    assert plotArgs["merged_orders"].equals(pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]}))
    assert plotArgs["filenameTemplate"] == "OBJECT_VIS.fits"
    assert plotArgs["settings"] is recipe.settings
    assert plotArgs["qcTable"] is recipe.qc
    assert captured["clean_up"] == [{"forceFail": False}]


def test_offset_two_cycles_extract_each_pair_before_final_stack(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """With `stack_before_extraction` off, each ON/OFF cycle gets its own extraction before the final stack."""
    # TWO ON FRAMES, JITTERED BY 0.3 ARCSEC, THEN TWO OFF FRAMES: TWO ON/OFF PAIRS
    headers = fixed_sky_run([(0.0, 0.0), (0.0, 0.3), (20.0, 19.7), (0.0, 0.1)])
    paths = [
        _write_prepared_frame(
            tmp_path / f"offset-{index}.fits",
            seed=90 + index,
            headerOverrides={**header, "MJD-OBS": 60_000.0 + index},
        )
        for index, header in enumerate(headers)
    ]
    recipe = _nodding_recipe(
        soxs_offset,
        log=log,
        tmp_path=tmp_path,
        objectPaths=paths,
        technique="ECHELLE,SLIT,OFFSET",
    )
    recipe.recipeSettings = {"use_flat": False, "stack_before_extraction": False}
    calls, captured, _ = _patch_nodding_collaborators(
        recipe,
        monkeypatch=monkeypatch,
        plotPath=tmp_path / "OBJECT_VIS_MERGED_QC.pdf",
        extractionPath=tmp_path / "OBJECT_VIS_EXTRACTED.fits",
    )

    productPath, _ = recipe.produce_product()

    assert productPath == str(tmp_path / "OBJECT_VIS_EXTRACTED.fits")
    assert calls == [
        "keywords",
        "keywords",
        "extract_cycle",
        "keywords",
        "keywords",
        "extract_cycle",
        "stack_extractions",
        "plot",
        "report",
        "clean_up",
    ]
    assert [entry["locationSetIndex"] for entry in captured["extract_cycle"]] == [1, 2]
    assert len(captured["stack_extractions"][0]["args"]) == 1
    assert [len(spectrum) for spectrum in captured["stack_extractions"][0]["args"][0]] == [1, 1]
    assert captured["clean_up"] == [{"forceFail": False}]


@pytest.mark.parametrize(
    ("recipeClass", "technique", "offsets", "errorType", "message"),
    [
        (
            soxs_nod,
            "ECHELLE,SLIT,NODDING",
            [{"ESO SEQ CUMOFF Y": 3.0}, {"ESO SEQ CUMOFF Y": 2.0}, {"ESO SEQ CUMOFF Y": -3.0}],
            Exception,
            "Found 2 A frames and 1 B frames. The number of A and B frames must be the same for nodding reductions.",
        ),
        (
            soxs_offset,
            "ECHELLE,SLIT,OFFSET",
            # TWO FRAMES AT THE OBJECT POSITION AND NONE AT THE SKY POSITION: 2 ON FRAMES AND 0 OFF FRAMES
            fixed_sky_run([(0.0, 0.0), (0.0, 0.1)]),
            OffsetClassificationError,
            "The template run that started at 2025-05-14T04:00:00 has 2 ON frames and no OFF frame. "
            "An offset reduction needs sky frames. Use soxs-stare for data taken without a sky position.",
        ),
    ],
)
def test_unbalanced_observing_inventory_fails_with_counts(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipeClass: type[Any],
    technique: str,
    offsets: list[dict[str, object]],
    errorType: type[Exception],
    message: str,
) -> None:
    """Unbalanced observing inventories fail before scientific processing."""
    objectPaths = [
        _write_prepared_frame(
            tmp_path / f"unbalanced-{index}.fits",
            seed=50 + index,
            headerOverrides=header,
        )
        for index, header in enumerate(offsets)
    ]
    recipe = _nodding_recipe(
        recipeClass,
        log=log,
        tmp_path=tmp_path,
        objectPaths=objectPaths,
        technique=technique,
    )
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **kwargs: None)

    with pytest.raises(Exception) as error:
        recipe.produce_product()

    assert type(error.value) is errorType
    assert str(error.value) == message


def test_stare_success_returns_last_sky_path_and_records_products(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Stare returns the residual path and records all sky products."""
    objectPath = _write_prepared_frame(
        tmp_path / "stare-object.fits",
        seed=61,
        headerOverrides={
            "DPR_TYPE": "OBJECT",
            "DPR_TECH": "ECHELLE,SLIT,STARE",
        },
    )
    recipe = bare_recipe(
        soxs_stare,
        log,
        arm="VIS",
        kw=_keyword,
        detectorParams={"ron": 3.0},
        inputFrames=RouteCollection(
            {
                _route(DPR_TYPE="OBJECT", DPR_TECH="ECHELLE,SLIT,STARE"): [str(objectPath)],
                _route(PRO_CATG="ORDER_TAB_VIS"): [str(tmp_path / "ORDER_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_TAB_VIS"): [str(tmp_path / "DISP_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_IMAGE_VIS"): [str(tmp_path / "DISP_IMAGE_VIS.fits")],
            }
        ),
        recipeName="soxs-stare",
        recipeSettings={
            "use_flat": False,
            "sky-subtraction": {"subtract_sky": True},
        },
        settings=pipeline_settings(tmp_path),
        generateReponseCurve=False,
        sofName="OBJECT_VIS",
        startNightDate="2024-01-02",
        workspaceRootPath=str(tmp_path),
        qcDir=str(tmp_path / "qc"),
        filenameTemplate="OBJECT_VIS.fits",
        qc=qc_table(),
        products=_empty_products(),
    )
    originalQc = recipe.qc.copy(deep=True)
    genericQc = qc_row(
        recipeName="soxs-stare",
        name="BADPIX NUM",
        value=4,
        unit="pixel",
        comment="Synthetic bad-pixel count",
    )
    spectroscopicQc = qc_row(
        recipeName="soxs-stare",
        name="ORDER CENTRE RESIDUAL",
        value=0.25,
        unit="pixel",
        comment="Synthetic order-centre residual",
    )
    combinedFrame = synthetic_ccd(seed=62, prepared=True)
    skyModel = synthetic_ccd(seed=63, prepared=True)
    skySubtracted = synthetic_ccd(seed=64, prepared=True)
    residuals = synthetic_ccd(seed=65, prepared=True)
    calls: list[str] = []
    captured: dict[str, list[dict[str, object]]] = {
        "stack": [],
        "detrend": [],
        "keywords": [],
        "sky": [],
        "write": [],
        "generic_qc": [],
        "spectroscopic_qc": [],
        "extractor": [],
        "plot": [],
        "clean_up": [],
    }

    def fake_stack(**kwargs: object) -> Any:
        calls.append("stack")
        result = combinedFrame.copy()
        captured["stack"].append({**kwargs, "result": result})
        return result

    monkeypatch.setattr(
        recipe,
        "clip_and_stack_with_counts",
        counted_stack(fake_stack),
    )

    def fake_detrend(**kwargs: object) -> Any:
        calls.append("detrend")
        result = combinedFrame.copy()
        captured["detrend"].append({**kwargs, "result": result})
        return result

    monkeypatch.setattr(
        recipe,
        "detrend",
        fake_detrend,
    )

    def fake_keywords(**kwargs: object) -> None:
        calls.append("keywords")
        captured["keywords"].append(kwargs)

    monkeypatch.setattr(
        recipe,
        "update_fits_keywords",
        fake_keywords,
    )
    writtenPaths: list[str] = []

    def fake_write(*args: object, **kwargs: object) -> str:
        calls.append("write")
        path = str(tmp_path / str(kwargs["filename"]))
        writtenPaths.append(path)
        captured["write"].append({"args": args, **kwargs, "path": path})
        return path

    monkeypatch.setattr(recipe, "_write", fake_write)
    monkeypatch.setattr(
        recipe,
        "report_output",
        lambda: calls.append("report") or recipe.qc,
    )
    monkeypatch.setattr(
        recipe,
        "clean_up",
        lambda **kwargs: (
            calls.append("clean_up"),
            captured["clean_up"].append(kwargs),
        )[-1],
    )

    stareModule = import_module("soxspipe.recipes.soxs_stare")

    class FakeSkySubtractor:
        def __init__(self, **kwargs: object) -> None:
            calls.append("sky")
            captured["sky"].append(kwargs)

        def subtract(self) -> tuple[Any, Any, Any, pd.DataFrame, pd.DataFrame]:
            calls.append("sky_subtract")
            return skyModel, skySubtracted, residuals, recipe.qc, recipe.products

    class FakeExtractor:
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        # NO TRACE TABLE, LIKE AN EXTRACTION THAT FOUND NO TRACE: THE RECIPE KEEPS NO 2D SPECTRUM OF IT (DY-2367)
        orderPixelTable = None
        # NO SLIT-EDGE SPILL, MATCHING horne_extraction.slitEdgeOrders
        slitEdgeOrders: list = []
        extractionNotes: list = []
        traceFallback: bool = False

        def __init__(self, **kwargs: object) -> None:
            calls.append("extractor")
            captured["extractor"].append(kwargs)

        def extract(self) -> tuple[Any, Any, pd.DataFrame, dict[int, int], str]:
            calls.append("extract")
            spectrum = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]})
            return (
                recipe.qc,
                recipe.products,
                spectrum,
                {"10-11": 11},
                str(tmp_path / "OBJECT_VIS_EXTRACTED.fits"),
            )

    monkeypatch.setattr(stareModule, "subtract_sky", FakeSkySubtractor)
    realClock = stareModule.utcnow_string
    clockReads: list[str] = []

    def counting_clock(*args: object, **kwargs: object) -> str:
        clockReads.append("read")
        return realClock(*args, **kwargs)

    monkeypatch.setattr(stareModule, "utcnow_string", counting_clock)

    def fake_generic_qc(**kwargs: object) -> pd.DataFrame:
        calls.append("generic_qc")
        captured["generic_qc"].append(kwargs)
        assert kwargs["qcTable"] is recipe.qc
        return pd.concat([kwargs["qcTable"], genericQc], ignore_index=True)

    def fake_spectroscopic_qc(**kwargs: object) -> pd.DataFrame:
        calls.append("spectroscopic_qc")
        captured["spectroscopic_qc"].append(kwargs)
        assert kwargs["qcTable"] is recipe.qc
        return pd.concat([kwargs["qcTable"], spectroscopicQc], ignore_index=True)

    monkeypatch.setattr(stareModule, "generic_quality_checks", fake_generic_qc)
    monkeypatch.setattr(
        stareModule,
        "spectroscopic_image_quality_checks",
        fake_spectroscopic_qc,
    )
    commonutils = import_module("soxspipe.commonutils")
    monkeypatch.setattr(commonutils, "horne_extraction", FakeExtractor)
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **kwargs: None)
    plotPath = tmp_path / "OBJECT_VIS_MERGED_QC.pdf"

    def fake_plot(**kwargs: object) -> tuple[pd.DataFrame, str]:
        calls.append("plot")
        captured["plot"].append(kwargs)
        return _spectrum_product(kwargs["products"], plotPath), str(plotPath)

    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        fake_plot,
    )

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == writtenPaths[-1]
    assert Path(returnedPath).name == "OBJECT_VIS_SKYSUB_RESIDUALS.fits"
    expectedQc = pd.concat([originalQc, genericQc, spectroscopicQc], ignore_index=True)
    pd.testing.assert_frame_equal(returnedQc, expectedQc)
    assert recipe.products["product_label"].tolist() == [
        "SKY_SUBTRACTED_OBJECT",
        "SKY_MODEL",
        "SKY_SUB_RESIDUALS",
        "MERGED_SPECTRUM",
    ]
    expectedSkyProducts = [
        {
            "soxspipe_recipe": "soxs-stare",
            "product_label": "SKY_SUBTRACTED_OBJECT",
            "file_name": "OBJECT_VIS_SKYSUB.fits",
            "file_type": "FITS",
            "obs_date_utc": "2024-01-02T03:04:05.678",
            "product_desc": "The sky-subtracted object (ERRS scaled by the sky-residual scatter if enabled)",
            "file_path": str(tmp_path / "OBJECT_VIS_SKYSUB.fits"),
            "label": "PROD",
        },
        {
            "soxspipe_recipe": "soxs-stare",
            "product_label": "SKY_MODEL",
            "file_name": "OBJECT_VIS_SKYMODEL.fits",
            "file_type": "FITS",
            "obs_date_utc": "2024-01-02T03:04:05.678",
            "product_desc": "The sky background model (ERRS is a copy of the object uncertainty)",
            "file_path": str(tmp_path / "OBJECT_VIS_SKYMODEL.fits"),
            "label": "PROD",
        },
        {
            "soxspipe_recipe": "soxs-stare",
            "product_label": "SKY_SUB_RESIDUALS",
            "file_name": "OBJECT_VIS_SKYSUB_RESIDUALS.fits",
            "file_type": "FITS",
            "obs_date_utc": "2024-01-02T03:04:05.678",
            "product_desc": "The sky subtraction residuals",
            "file_path": str(tmp_path / "OBJECT_VIS_SKYSUB_RESIDUALS.fits"),
            "label": "PROD",
        },
    ]
    assert list(recipe.products.columns) == [
        "soxspipe_recipe",
        "product_label",
        "file_name",
        "file_type",
        "obs_date_utc",
        "reduction_date_utc",
        "product_desc",
        "file_path",
        "label",
    ]
    reductionDates = []
    for row, expected in zip(recipe.products.iloc[:3].to_dict("records"), expectedSkyProducts, strict=True):
        reductionDates.append(row.pop("reduction_date_utc"))
        assert row == expected
    # THE THREE SKY PRODUCTS ARE STAMPED WITH ONE REDUCTION TIME, RENDERED TO
    # WHOLE SECONDS
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", reductionDates[0])
    assert len(set(reductionDates)) == 1
    # ONE CLOCK READ FEEDS ALL THREE ROWS. A SECOND MINT WITHIN THE SAME
    # SECOND WOULD PASS THE SHARED-VALUE ASSERTION ABOVE, BUT NOT THIS ONE
    assert clockReads == ["read"]
    _assert_merged_product(recipe.products, plotPath)
    assert calls == [
        "stack",
        "detrend",
        "keywords",
        "sky",
        "sky_subtract",
        "write",
        "write",
        "write",
        "generic_qc",
        "spectroscopic_qc",
        "extractor",
        "extract",
        "plot",
        "report",
        "clean_up",
    ]
    stackArgs = captured["stack"][0]
    assert stackArgs["recipe"] == "soxs_stare"
    assert stackArgs["frames"][0].header["DATE-OBS"] == recipe.dateObs
    detrendArgs = captured["detrend"][0]
    assert detrendArgs["inputFrame"] is stackArgs["result"]
    assert captured["keywords"][0]["frame"] is detrendArgs["result"]
    assert detrendArgs["master_bias"] is False
    assert detrendArgs["dark"] is False
    assert detrendArgs["master_flat"] is False
    assert detrendArgs["order_table"] == str(tmp_path / "ORDER_TAB_VIS.fits")
    skyArgs = captured["sky"][0]
    assert skyArgs["objectFrame"] is captured["keywords"][0]["frame"]
    assert skyArgs["twoDMap"] == str(tmp_path / "DISP_IMAGE_VIS.fits")
    assert skyArgs["dispMap"] == str(tmp_path / "DISP_TAB_VIS.fits")
    assert skyArgs["settings"] is recipe.settings
    pd.testing.assert_frame_equal(skyArgs["qcTable"], originalQc)
    expectedFrames = [skySubtracted, skyModel, residuals]
    expectedFilenames = [
        "OBJECT_VIS_SKYSUB.fits",
        "OBJECT_VIS_SKYMODEL.fits",
        "OBJECT_VIS_SKYSUB_RESIDUALS.fits",
    ]
    assert all(entry["frame"] is expected for entry, expected in zip(captured["write"], expectedFrames, strict=True))
    assert [entry["filename"] for entry in captured["write"]] == expectedFilenames
    assert all(entry["filedir"] == str(tmp_path) for entry in captured["write"])
    assert all(entry["overwrite"] is True for entry in captured["write"])
    assert captured["write"][0]["maskToZero"] is True
    for entry in captured["write"]:
        assert entry["frame"].header["DATE-OBS"] == "2024-01-02T03:04:05.678"
        assert str(entry["frame"].unit) == "electron"
        assert entry["frame"].uncertainty is not None
    extractorArgs = captured["extractor"][0]
    assert extractorArgs["skySubtractedFrame"] is skySubtracted
    assert extractorArgs["subtractedFrame"] is skyModel
    assert extractorArgs["twoDMapPath"] == str(tmp_path / "DISP_IMAGE_VIS.fits")
    assert extractorArgs["dispersionMap"] == str(tmp_path / "DISP_TAB_VIS.fits")
    assert extractorArgs["recipeSettings"] is recipe.recipeSettings
    assert extractorArgs["productsTable"] is captured["plot"][0]["products"]
    plotArgs = captured["plot"][0]
    assert plotArgs["filenameTemplate"] == "OBJECT_VIS.fits"
    assert plotArgs["qcDir"] == str(tmp_path / "qc")
    assert plotArgs["settings"] is recipe.settings
    assert captured["clean_up"] == [{"forceFail": False}]


def test_stare_uses_flux_standard_frames_when_object_frames_are_absent(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A flux standard is the established fallback input for response generation."""
    standardPath = _write_prepared_frame(
        tmp_path / "flux-standard.fits",
        seed=71,
        headerOverrides={
            "DPR_TYPE": "STD,FLUX",
            "DPR_TECH": "ECHELLE,SLIT,STARE",
        },
    )
    recipe = bare_recipe(
        soxs_stare,
        log,
        arm="VIS",
        kw=_keyword,
        detectorParams={"ron": 3.0},
        inputFrames=RouteCollection(
            {
                _route(DPR_TYPE="OBJECT", DPR_TECH="ECHELLE,SLIT,STARE"): [],
                _route(DPR_TYPE="OBJECT,ASYNC", DPR_TECH="ECHELLE,SLIT,STARE"): [],
                _route(DPR_TYPE="STD,FLUX", DPR_TECH="ECHELLE,SLIT,STARE"): [str(standardPath)],
            }
        ),
        recipeSettings={"sky-subtraction": {"subtract_sky": False}},
        settings=pipeline_settings(tmp_path),
        generateReponseCurve=False,
    )

    class StopAfterInputSelection(Exception):
        """Terminate the test at the first downstream orchestration boundary."""

    def stop_after_stack(**kwargs: object) -> None:
        assert len(kwargs["frames"]) == 1
        raise StopAfterInputSelection()

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", stop_after_stack)

    with pytest.raises(StopAfterInputSelection):
        recipe.produce_product()

    assert recipe.generateReponseCurve is True


@pytest.mark.parametrize(
    ("frameType", "technique", "settingsOverrides", "expectedSkySubtraction"),
    [
        ("STD,TELLURIC", "ECHELLE,SLIT,STARE", {}, True),
        ("LAMP,FLAT", "ECHELLE,PINHOLE", {"PAE": True}, False),
        ("STD,FLUX", "ECHELLE,SLIT,NODDING", {}, True),
    ],
)
def test_stare_selects_supported_non_object_fallbacks(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    frameType: str,
    technique: str,
    settingsOverrides: dict[str, object],
    expectedSkySubtraction: bool,
) -> None:
    """Each documented non-object frame type reaches the shared stack boundary."""
    fallbackPath = _write_prepared_frame(
        tmp_path / f"{frameType.replace(',', '_')}.fits",
        seed=74,
        headerOverrides={"DPR_TYPE": frameType, "DPR_TECH": technique},
    )
    recipe = bare_recipe(soxs_stare, log, arm="VIS", kw=_keyword, detectorParams={"ron": 3.0})
    routes = {
        _route(DPR_TYPE="OBJECT", DPR_TECH="ECHELLE,SLIT,STARE"): [],
        _route(DPR_TYPE="OBJECT,ASYNC", DPR_TECH="ECHELLE,SLIT,STARE"): [],
        _route(DPR_TYPE="STD,FLUX", DPR_TECH="ECHELLE,SLIT,STARE"): [],
        _route(DPR_TYPE="STD,TELLURIC", DPR_TECH="ECHELLE,SLIT,STARE"): [],
        _route(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,PINHOLE"): [],
        _route(DPR_TYPE="STD,FLUX", DPR_TECH="ECHELLE,SLIT,NODDING"): [],
        _route(DPR_TYPE=frameType, DPR_TECH=technique): [str(fallbackPath)],
    }
    recipe.inputFrames = RouteCollection(routes)
    recipe.recipeSettings = {"sky-subtraction": {"subtract_sky": True}}
    recipe.settings = {**pipeline_settings(tmp_path), **settingsOverrides}
    recipe.generateReponseCurve = False

    class StopAfterInputSelection(Exception):
        """Terminate at the first shared downstream collaborator."""

    def stop_after_stack(**kwargs: object) -> None:
        assert len(kwargs["frames"]) == 1
        raise StopAfterInputSelection()

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", stop_after_stack)

    with pytest.raises(StopAfterInputSelection):
        recipe.produce_product()

    assert recipe.subtractSky is expectedSkySubtraction


def _stare_standard_recipe(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    standardPaths: list[Path],
) -> tuple[Any, list[str], list[dict[str, object]], list[dict[str, object]]]:
    """Return a stare recipe reading ``standardPaths`` as flux-standard frames, with the extractor and response faked.

    Also returns the call log, the extractor arguments and the response arguments the fakes record.
    """
    recipe = bare_recipe(
        soxs_stare,
        log,
        arm="VIS",
        kw=_keyword,
        detectorParams={"ron": 3.0},
        inputFrames=RouteCollection(
            {
                _route(DPR_TYPE="OBJECT", DPR_TECH="ECHELLE,SLIT,STARE"): [],
                _route(DPR_TYPE="OBJECT,ASYNC", DPR_TECH="ECHELLE,SLIT,STARE"): [],
                _route(DPR_TYPE="STD,FLUX", DPR_TECH="ECHELLE,SLIT,STARE"): [str(path) for path in standardPaths],
                _route(PRO_CATG="ORDER_TAB_VIS"): [str(tmp_path / "ORDER_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_TAB_VIS"): [str(tmp_path / "DISP_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_IMAGE_VIS"): [str(tmp_path / "DISP_IMAGE_VIS.fits")],
            }
        ),
        recipeName="soxs-stare",
        recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}},
        settings=pipeline_settings(tmp_path),
        generateReponseCurve=False,
        sofName="STANDARD_VIS",
        startNightDate="2024-01-02",
        workspaceRootPath=str(tmp_path),
        qcDir=str(tmp_path / "qc"),
        filenameTemplate="STANDARD_VIS.fits",
        qc=qc_table(),
        products=_empty_products(),
    )
    combinedFrame = synthetic_ccd(seed=73, prepared=True)
    calls: list[str] = []
    extractionArguments: list[dict[str, object]] = []
    responseArguments: list[dict[str, object]] = []

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", counted_stack(lambda **_: combinedFrame.copy()))
    monkeypatch.setattr(recipe, "detrend", lambda **_: combinedFrame.copy())
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **_: calls.append("keywords"))
    monkeypatch.setattr(recipe, "report_output", lambda: calls.append("report") or recipe.qc)
    monkeypatch.setattr(
        recipe,
        "clean_up",
        lambda **kwargs: calls.append(f"clean_up:{kwargs['forceFail']}"),
    )

    class FakeExtractor:
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        # NO TRACE TABLE, LIKE AN EXTRACTION THAT FOUND NO TRACE: THE RECIPE KEEPS NO 2D SPECTRUM OF IT (DY-2367)
        orderPixelTable = None
        # NO SLIT-EDGE SPILL, MATCHING horne_extraction.slitEdgeOrders
        slitEdgeOrders: list = []
        extractionNotes: list = []
        traceFallback: bool = False

        def __init__(self, **kwargs: object) -> None:
            extractionArguments.append(kwargs)
            calls.append("extractor")

        def extract(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[int, int], str]:
            calls.append("extract")
            extractionNumber = len(extractionArguments)
            spectrum = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0], "SKY_COUNTS": [3.0]})
            return (
                recipe.qc,
                recipe.products,
                spectrum,
                {"10-11": 11},
                str(tmp_path / f"extracted-{extractionNumber}.fits"),
            )

    class FakeResponse:
        def __init__(self, **kwargs: object) -> None:
            responseArguments.append(kwargs)
            calls.append("response")

        def get(self) -> tuple[pd.DataFrame, pd.DataFrame, str]:
            calls.append("response_get")
            return recipe.qc, recipe.products, "synthetic response mismatch"

    commonutils = import_module("soxspipe.commonutils")
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(commonutils, "horne_extraction", FakeExtractor)
    monkeypatch.setattr(commonutils, "response_function", FakeResponse)
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **_: None)
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (kwargs["products"], str(tmp_path / "merged.pdf")),
    )

    return recipe, calls, extractionArguments, responseArguments


def test_stare_generates_a_response_from_a_flux_standard(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A flux standard takes the unflattened extraction through response creation."""
    standardPath = _write_prepared_frame(
        tmp_path / "response-standard.fits",
        seed=72,
        headerOverrides={
            "DPR_TYPE": "STD,FLUX",
            "DPR_TECH": "ECHELLE,SLIT,STARE",
            # A STANDARD NEEDS A POSITIVE EXPOSURE TIME BEFORE IT CAN BUILD A RESPONSE (DY-1714)
            "EXPTIME": 300.0,
        },
    )
    recipe, calls, extractionArguments, responseArguments = _stare_standard_recipe(
        log, tmp_path, monkeypatch, [standardPath]
    )

    productPath, returnedQc = recipe.produce_product()

    assert productPath is None
    assert returnedQc is recipe.qc
    assert recipe.generateReponseCurve is True
    assert calls == [
        "keywords",
        "extractor",
        "extract",
        "extractor",
        "extract",
        "response",
        "response_get",
        "report",
        "clean_up:synthetic response mismatch",
    ]
    assert extractionArguments[0].get("notFlattened", False) is False
    assert extractionArguments[1]["notFlattened"] is True
    assert responseArguments[0]["stdExtractionPath"] == str(tmp_path / "extracted-1.fits")
    assert responseArguments[0]["stdNotFlatExtractionPath"] == str(tmp_path / "extracted-2.fits")
    # THE RAW FRAME IDENTIFIES THE STAR, NOT THE MERGED SPECTRUM (DY-2736)
    assert [header["EXPTIME"] for header in responseArguments[0]["standardHeaders"]] == [300.0]
    assert responseArguments[0]["orderJoins"] == {"10-11": 11}


def test_stare_response_uses_the_mean_airmass_of_every_stacked_standard_frame(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The response curve corrects extinction at the same mean airmass flux calibration uses (DY-1713)."""
    # ARRANGE
    standardPaths = [
        _write_prepared_frame(
            tmp_path / f"response-standard-{index}.fits",
            seed=72 + index,
            headerOverrides={
                "DPR_TYPE": "STD,FLUX",
                "DPR_TECH": "ECHELLE,SLIT,STARE",
                "HIERARCH ESO TEL AIRM START": start,
                "HIERARCH ESO TEL AIRM END": start + 0.2,
                "EXPTIME": exptime,
            },
        )
        for index, (start, exptime) in enumerate([(1.1, 300.0), (2.1, 300.0)])
    ]
    recipe, _, _, responseArguments = _stare_standard_recipe(log, tmp_path, monkeypatch, standardPaths)

    # ACT
    recipe.produce_product()

    # ASSERT: THE MEAN OF THE MIDPOINTS 1.2 AND 2.2, NOT THE FIRST FRAME'S MIDPOINT OF 1.2 (THE EXPOSURES ARE EQUAL)
    assert responseArguments[0]["airmass"] == pytest.approx(1.7)


def test_stare_response_refuses_standard_frames_with_unequal_exposure_times(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The response divides by one exposure time, so standard frames of different length are refused (DY-1714)."""
    # ARRANGE
    standardPaths = [
        _write_prepared_frame(
            tmp_path / f"response-standard-{index}.fits",
            seed=72 + index,
            headerOverrides={
                "DPR_TYPE": "STD,FLUX",
                "DPR_TECH": "ECHELLE,SLIT,STARE",
                "ARCFILE": f"SOXS.STD{index}.fits",
                "EXPTIME": exptime,
            },
        )
        for index, exptime in enumerate([300.0, 60.0])
    ]
    recipe, _, _, responseArguments = _stare_standard_recipe(log, tmp_path, monkeypatch, standardPaths)

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"SOXS\.STD1\.fits \(60"):
        recipe.produce_product()
    assert responseArguments == []


def test_stare_flux_calibration_refuses_object_frames_with_unequal_exposure_times(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Flux calibration divides by one exposure time, so object frames of different length are refused (DY-1714)."""
    # ARRANGE
    recipe = bare_recipe(
        soxs_stare,
        log,
        kw=_keyword,
        arm="VIS",
        settings=pipeline_settings(tmp_path),
        recipeName="soxs-stare",
        sofName="OBJECT_VIS",
        startNightDate="2024-01-02",
    )
    frames = [
        synthetic_ccd(
            seed=70 + index, prepared=True, headerOverrides={"ARCFILE": f"SOXS.OBJ{index}.fits", "EXPTIME": exptime}
        )
        for index, exptime in enumerate([300.0, 60.0])
    ]

    class FakeFluxCalibrator:
        def __init__(self, **kwargs: object) -> None:
            pytest.fail("a spectrum was flux calibrated from frames of unequal exposure time")

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "flux_calibration", FakeFluxCalibrator)
    monkeypatch.setattr(
        import_module("soxspipe.recipes.soxs_stare"), "get_calibrations_path", lambda **_: str(tmp_path)
    )
    monkeypatch.setattr(
        import_module("soxspipe.recipes.soxs_stare"),
        "detector_lookup",
        lambda **_: type("Lookup", (), {"get": lambda _, __: {"extinction": "extinction.dat"}})(),
    )

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"SOXS\.OBJ1\.fits \(60"):
        recipe._flux_calibrate_spectrum("RESP_TAB_VIS.fits", pd.DataFrame(), frames[0], frames)


def test_stare_flux_calibrates_an_extracted_spectrum_when_response_exists(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Stare applies a supplied response and creates calibrated QC output."""
    from astropy.table import Table

    objectPath = _write_prepared_frame(
        tmp_path / "stare-standard.fits",
        seed=66,
        headerOverrides={
            "DPR_TYPE": "OBJECT",
            "DPR_TECH": "ECHELLE,SLIT,STARE",
            "HIERARCH ESO TEL AIRM START": 1.0,
            "HIERARCH ESO TEL AIRM END": 1.2,
            "EXPTIME": 120.0,
        },
    )
    responsePath = response_product_fits(tmp_path / "RESP_TAB_VIS.fits")
    # THE CALIBRATOR OVERWRITES THE SPECTRUM TABLE THE EXTRACTOR WROTE, AND ADDS NO PRODUCT ROW (DY-2346)
    spectrumPath = tmp_path / "extracted.fits"
    recipe = bare_recipe(
        soxs_stare,
        log,
        arm="VIS",
        kw=_keyword,
        detectorParams={"ron": 3.0},
        inputFrames=RouteCollection(
            {
                _route(DPR_TYPE="OBJECT", DPR_TECH="ECHELLE,SLIT,STARE"): [str(objectPath)],
                _route(PRO_CATG="ORDER_TAB_VIS"): [str(tmp_path / "ORDER_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_TAB_VIS"): [str(tmp_path / "DISP_TAB_VIS.fits")],
                _route(PRO_CATG="DISP_IMAGE_VIS"): [str(tmp_path / "DISP_IMAGE_VIS.fits")],
                _route(PRO_CATG="RESP_TAB_VIS"): [str(responsePath)],
            }
        ),
        recipeName="soxs-stare",
        recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}},
        settings=pipeline_settings(tmp_path),
        generateReponseCurve=False,
        sofName="OBJECT_VIS",
        startNightDate="2024-01-02",
        workspaceRootPath=str(tmp_path),
        qcDir=str(tmp_path / "qc"),
        filenameTemplate="OBJECT_VIS.fits",
        qc=qc_table(),
        products=_empty_products(),
    )
    combinedFrame = synthetic_ccd(seed=67, prepared=True)
    combinedFrame.header["HIERARCH ESO TEL AIRM END"] = 1.2
    combinedFrame.header["EXPTIME"] = 120.0
    calls: list[str] = []

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", counted_stack(lambda **_: combinedFrame.copy()))
    monkeypatch.setattr(recipe, "detrend", lambda **_: combinedFrame.copy())
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **_: calls.append("keywords"))
    monkeypatch.setattr(recipe, "report_output", lambda: calls.append("report") or recipe.qc)
    monkeypatch.setattr(recipe, "clean_up", lambda **kwargs: calls.append(f"clean_up:{kwargs['forceFail']}"))

    class FakeExtractor:
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        # NO TRACE TABLE, LIKE AN EXTRACTION THAT FOUND NO TRACE: THE RECIPE KEEPS NO 2D SPECTRUM OF IT (DY-2367)
        orderPixelTable = None
        # NO SLIT-EDGE SPILL, MATCHING horne_extraction.slitEdgeOrders
        slitEdgeOrders: list = []
        extractionNotes: list = []
        traceFallback: bool = False
        extractionNotes = [("WARNING", "Order skipped: 7")]

        def __init__(self, **kwargs: object) -> None:
            calls.append("extractor")

        def extract(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[int, int], str]:
            calls.append("extract")
            spectrum = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0], "SKY_COUNTS": [3.0]})
            return recipe.qc, recipe.products, spectrum, {"10-11": 11}, str(tmp_path / "extracted.fits")

    class FakeFluxCalibrator:
        def __init__(self, **kwargs: object) -> None:
            assert kwargs["responseFunction"] == str(responsePath)
            # THE RAW FRAME'S START AND END MIDPOINT, NOT THE END AIRMASS ON THE STACKED HEADER (DY-1695)
            assert kwargs["airmass"] == pytest.approx(1.1)
            assert kwargs["exptime"] == 120.0
            calls.append("flux_calibrator")

        def calibrate(self) -> tuple[str, pd.DataFrame]:
            calls.append("calibrate")
            Table({"WAVE": [500.0], "FLUX": [2.5]}).write(spectrumPath, overwrite=True)
            return str(spectrumPath), _empty_products()

    commonutils = import_module("soxspipe.commonutils")
    stareModule = import_module("soxspipe.recipes.soxs_stare")
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(commonutils, "horne_extraction", FakeExtractor)
    monkeypatch.setattr(commonutils, "flux_calibration", FakeFluxCalibrator)
    monkeypatch.setattr(
        stareModule,
        "detector_lookup",
        lambda **_: type("Lookup", (), {"get": lambda _, __: {"extinction": "extinction.dat"}})(),
    )
    monkeypatch.setattr(stareModule, "get_calibrations_path", lambda **_: str(tmp_path))
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **_: None)

    plotNotes: list[object] = []

    def fake_plot(**kwargs: object) -> tuple[pd.DataFrame, str]:
        calls.append(f"plot:{kwargs['fluxCalibrated']}")
        plotNotes.append(kwargs["extractionNotes"])
        return kwargs["products"], str(tmp_path / "merged.pdf")

    monkeypatch.setattr(toolkit, "plot_merged_spectrum_qc", fake_plot)

    asciiCalls: list[tuple[str, bool]] = []
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.spectrum_ascii"),
        "write_ascii_spectrum_product",
        lambda path, isFluxCalibrated, products, *_: asciiCalls.append((path, isFluxCalibrated)) or products,
    )

    productPath, returnedQc = recipe.produce_product()

    assert productPath is None
    assert returnedQc is recipe.qc
    assert calls == [
        "keywords",
        "extractor",
        "extract",
        "flux_calibrator",
        "calibrate",
        "plot:False",
        "plot:True",
        "report",
        "clean_up:False",
    ]
    assert plotNotes == [["WARNING: Order skipped: 7"]] * 2
    # THE ASCII SPECTRUM IS WRITTEN ONCE FROM THE EXTRACTION'S OWN PATH, WHICH THE CALIBRATOR OVERWROTE
    assert asciiCalls == [(str(tmp_path / "extracted.fits"), True)]


def _cycle_recipe(
    recipeClass: type,
    recipeName: str,
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    extractorNotes: list[tuple[str, list[tuple[str, str]]]],
) -> Any:
    """Build a nod or offset recipe whose extractors report the given ``(noddingSequence, notes)`` in turn."""
    import soxspipe.commonutils as commonutils

    nodModule = import_module("soxspipe.recipes.soxs_nod")
    recipe = bare_recipe(
        recipeClass,
        log,
        detectorParams={"ron": 3.0},
        recipeName=recipeName,
        sofName="SYNTHETIC",
        qc=qc_table().iloc[0:0].copy(),
        products=_empty_products(),
        settings={"instrument": "soxs"},
        recipeSettings={"save_single_frame_extractions": False},
        twoDMap="two-d-map.fits",
        dispMap="dispersion-map.fits",
        startNightDate="2024-01-02",
        arm="VIS",
        kw=_keyword,
        productDir=str(tmp_path),
    )
    # produce_product SETS THIS FROM THE RAW FRAMES; FALSE LETS THE EXTRACTOR USE ITS OWN FRAME HEADER
    recipe.scienceHeaders = False
    reports = iter(extractorNotes)

    class Extractor:
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        slitEdgeOrders: list = []

        def __init__(self, **kwargs: object) -> None:
            self.noddingSequence, self.extractionNotes = next(reports)

        def extract(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[int, int], str]:
            spectrum = pd.DataFrame({"WAVE": [500.0], "FLUX": [1.0]})
            return recipe.qc, recipe.products, spectrum, {"10-11": 1}, "extraction.fits"

    monkeypatch.setattr(commonutils, "horne_extraction", Extractor)
    monkeypatch.setattr(nodModule, "generic_quality_checks", lambda **kwargs: kwargs["qcTable"])
    monkeypatch.setattr(nodModule, "spectroscopic_image_quality_checks", lambda **kwargs: kwargs["qcTable"])
    return recipe


def _run_cycle(recipe: Any, *, notFlattened: bool = False, locationSetIndex: object = 1) -> None:
    recipe.process_single_ab_nodding_cycle(
        aFrame=synthetic_ccd(shape=(3, 3), seed=11, prepared=True),
        bFrame=synthetic_ccd(shape=(3, 3), seed=12, prepared=True),
        locationSetIndex=locationSetIndex,
        orderTablePath="orders.fits",
        notFlattened=notFlattened,
    )


def test_nod_cycle_collects_the_notes_of_both_extractors_tagged_with_their_nodding_sequence(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    recipe = _cycle_recipe(
        soxs_nod,
        "soxs-nod",
        log,
        tmp_path,
        monkeypatch,
        [("_A1", [("WARNING", "Order skipped: 12")]), ("_B1", [("ERROR", "spill")])],
    )

    _run_cycle(recipe)

    assert recipe.extractionNotes == ("[A1] WARNING: Order skipped: 12", "[B1] ERROR: spill")


def test_nod_cycle_does_not_collect_notes_from_the_notflat_reextraction(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The response-curve pass is never plotted on the merged spectrum, so its notes stay on its own plot."""
    recipe = _cycle_recipe(
        soxs_nod,
        "soxs-nod",
        log,
        tmp_path,
        monkeypatch,
        [("_A1", [("WARNING", "flat")]), ("_B1", []), ("_A1", [("WARNING", "notflat only")]), ("_B1", [])],
    )

    _run_cycle(recipe)
    _run_cycle(recipe, notFlattened=True)

    assert recipe.extractionNotes == ("[A1] WARNING: flat",)


def test_nod_recipe_removes_duplicate_notes_across_cycles_keeping_first_seen_order(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sameWarning = [("WARNING", "Order skipped: 12")]
    recipe = _cycle_recipe(
        soxs_nod,
        "soxs-nod",
        log,
        tmp_path,
        monkeypatch,
        [("_A1", sameWarning), ("_B1", sameWarning), ("_A1", sameWarning), ("_B1", [("ERROR", "late")])],
    )

    _run_cycle(recipe)
    _run_cycle(recipe)

    assert recipe.extractionNotes == (
        "[A1] WARNING: Order skipped: 12",
        "[B1] WARNING: Order skipped: 12",
        "[B1] ERROR: late",
    )


def test_offset_cycle_collects_the_single_extractors_notes_with_its_sequence_tag(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    recipe = _cycle_recipe(
        soxs_offset,
        "soxs-offset",
        log,
        tmp_path,
        monkeypatch,
        [("_STACK", [("WARNING", "Order skipped: 3")])],
    )

    _run_cycle(recipe, locationSetIndex=STACKED_LOCATION_SET)

    assert recipe.extractionNotes == ("[STACK] WARNING: Order skipped: 3",)


def test_cycle_notes_have_no_tag_when_the_extractor_has_no_nodding_sequence(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    recipe = _cycle_recipe(soxs_offset, "soxs-offset", log, tmp_path, monkeypatch, [("", [("WARNING", "bare")])])

    _run_cycle(recipe)

    assert recipe.extractionNotes == ("WARNING: bare",)


@pytest.mark.parametrize(
    ("recipeClass", "plotMethod"),
    [(soxs_nod, "_plot_nod_stacked_spectrum_qcs"), (soxs_offset, "_plot_stacked_spectrum_qcs")],
)
def test_nod_and_offset_merged_plots_both_receive_the_collected_notes(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    recipeClass: type,
    plotMethod: str,
) -> None:
    from astropy.table import Table

    fluxPath = tmp_path / "FLUXCAL.fits"
    Table({"WAVE": [500.0], "FLUX": [2.5]}).write(fluxPath)
    recipe = bare_recipe(
        recipeClass,
        log,
        products=_empty_products(),
        qcDir=str(tmp_path),
        filenameTemplate="OBJECT_VIS.fits",
        dateObs="2024-01-02T03:04:05.678",
        arm="VIS",
        recipeName="soxs-nod",
        qc=qc_table(),
        settings={},
        extractionNotes=["[A1] WARNING: Order skipped: 12"],
    )
    plots: list[dict[str, object]] = []
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (plots.append(kwargs), (kwargs["products"], "plot.pdf"))[-1],
    )

    getattr(recipe, plotMethod)(pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]}), {"10-11": 11}, str(fluxPath))

    assert [plot["fluxCalibrated"] for plot in plots] == [False, True]
    assert [plot["extractionNotes"] for plot in plots] == [["[A1] WARNING: Order skipped: 12"]] * 2


@pytest.mark.parametrize(
    ("recipeClass", "plotMethod"),
    [(soxs_nod, "_plot_nod_stacked_spectrum_qcs"), (soxs_offset, "_plot_stacked_spectrum_qcs")],
)
def test_nod_and_offset_pass_the_2d_file_to_the_flux_calibrated_plot_only(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    recipeClass: type,
    plotMethod: str,
) -> None:
    from astropy.table import Table

    fluxPath = tmp_path / "FLUXCAL.fits"
    Table({"WAVE": [500.0], "FLUX": [2.5]}).write(fluxPath)
    recipe = bare_recipe(
        recipeClass,
        log,
        products=_empty_products(),
        qcDir=str(tmp_path),
        filenameTemplate="OBJECT_VIS.fits",
        dateObs="2024-01-02T03:04:05.678",
        arm="VIS",
        recipeName="soxs-nod",
        qc=qc_table(),
        settings={},
        extractionNotes=[],
        rectified2dPath=str(tmp_path / "OBJECT_VIS_2D.fits"),
    )
    plots: list[dict[str, object]] = []
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (plots.append(kwargs), (kwargs["products"], "plot.pdf"))[-1],
    )

    getattr(recipe, plotMethod)(pd.DataFrame({"WAVE": [500.0], "SNR": [20.0]}), {"10-11": 11}, str(fluxPath))

    assert [plot["fluxCalibrated"] for plot in plots] == [False, True]
    assert "rectified2dPath" not in plots[0]
    assert plots[1]["rectified2dPath"] == str(tmp_path / "OBJECT_VIS_2D.fits")


def test_stare_passes_the_2d_file_to_the_flux_calibrated_plot_only(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from astropy.table import Table

    fluxPath = tmp_path / "FLUXCAL.fits"
    Table({"WAVE": [500.0], "FLUX": [2.5]}).write(fluxPath)
    recipe = bare_recipe(
        soxs_stare,
        log,
        products=_empty_products(),
        qcDir=str(tmp_path),
        filenameTemplate="OBJECT_VIS.fits",
        dateObs="2024-01-02T03:04:05.678",
        arm="VIS",
        recipeName="soxs-stare",
        qc=qc_table(),
        settings={},
        rectified2dPath=str(tmp_path / "OBJECT_VIS_2D.fits"),
    )
    plots: list[dict[str, object]] = []
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (plots.append(kwargs), (kwargs["products"], "plot.pdf"))[-1],
    )
    merged = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0], "SKY_COUNTS": [3.0]})

    recipe._plot_merged_spectrum_qcs(merged, {"10-11": 11}, str(fluxPath), [])

    assert [plot["fluxCalibrated"] for plot in plots] == [False, True]
    assert "rectified2dPath" not in plots[0]
    assert plots[1]["rectified2dPath"] == str(tmp_path / "OBJECT_VIS_2D.fits")


def test_stare_merged_plots_receive_the_extractors_notes(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from astropy.table import Table

    fluxPath = tmp_path / "FLUXCAL.fits"
    Table({"WAVE": [500.0], "FLUX": [2.5]}).write(fluxPath)
    recipe = bare_recipe(
        soxs_stare,
        log,
        products=_empty_products(),
        qcDir=str(tmp_path),
        filenameTemplate="OBJECT_VIS.fits",
        dateObs="2024-01-02T03:04:05.678",
        arm="VIS",
        recipeName="soxs-stare",
        qc=qc_table(),
        settings={},
    )
    plots: list[dict[str, object]] = []
    toolkit = import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(
        toolkit,
        "plot_merged_spectrum_qc",
        lambda **kwargs: (plots.append(kwargs), (kwargs["products"], "plot.pdf"))[-1],
    )
    merged = pd.DataFrame({"WAVE": [500.0], "SNR": [20.0], "SKY_COUNTS": [3.0]})

    recipe._plot_merged_spectrum_qcs(merged, {"10-11": 11}, str(fluxPath), [("ERROR", "spill"), ("WARNING", "skipped")])

    assert [plot["extractionNotes"] for plot in plots] == [["ERROR: spill", "WARNING: skipped"]] * 2
