"""Recipe orchestration contracts with scientific collaborators isolated."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.recipes import soxs_mbias, soxs_mdark, soxs_mflat
from tests.factories import (
    pipeline_settings,
    prepared_fits,
    product_table,
    qc_row,
    qc_table,
    synthetic_ccd,
)
from tests.factories.bare_recipes import bare_recipe

pytestmark = pytest.mark.integration


@dataclass
class FakeFrameCollection:
    """Small image collection that records recipe queries."""

    ccdFrames: list[object] = field(default_factory=list)
    filePathsByToken: dict[str, list[str]] = field(default_factory=dict)
    calls: list[tuple[str, object]] = field(default_factory=list)
    activePaths: list[str] = field(default_factory=list)

    @property
    def files(self) -> list[str]:
        return [f"synthetic_{index}.fits" for index in range(len(self.ccdFrames))]

    def ccds(self, **kwargs: object) -> list[object]:
        self.calls.append(("ccds", kwargs))
        return list(self.ccdFrames)

    def files_filtered(
        self,
        *,
        include_path: bool,
        **filters: object,
    ) -> list[str]:
        self.calls.append(("files_filtered", filters))
        if self.activePaths:
            return list(self.activePaths)
        for token, paths in self.filePathsByToken.items():
            if token in filters.values():
                return list(paths)
        return []

    def filter(self, **filters: object) -> FakeFrameCollection:
        self.calls.append(("filter", filters))
        selectedPaths = next(
            (paths for token, paths in self.filePathsByToken.items() if token in filters.values()),
            [],
        )
        return FakeFrameCollection(
            ccdFrames=self.ccdFrames,
            filePathsByToken=self.filePathsByToken,
            calls=self.calls,
            activePaths=list(selectedPaths),
        )


def _empty_products() -> Any:
    return product_table().iloc[0:0].copy()


def _empty_qc() -> Any:
    return qc_table().iloc[0:0].copy()


def _assert_product_row(
    row: pd.Series,
    *,
    recipeName: str,
    productLabel: str,
    fileType: str,
    productPath: Path,
    description: str,
) -> None:
    assert set(row.index) == {
        "soxspipe_recipe",
        "product_label",
        "file_name",
        "file_type",
        "obs_date_utc",
        "reduction_date_utc",
        "product_desc",
        "file_path",
        "label",
    }
    assert row["soxspipe_recipe"] == recipeName
    assert row["product_label"] == productLabel
    assert row["file_name"] == productPath.name
    assert row["file_type"] == fileType
    assert row["obs_date_utc"] == "2024-01-02T03:04:05.678"
    assert isinstance(row["reduction_date_utc"], str)
    assert row["reduction_date_utc"]
    assert row["product_desc"] == description
    assert row["file_path"] == str(productPath)
    assert row["label"] == "PROD"


# THE MEAN OF THE PER-FRAME CLIPPED STANDARD DEVIATIONS THE FAKE SUBTRACTION REPORTS
MEAN_FRAME_RON = 3.0
# THE HEADER READ NOISE THE PREPARED RAW BIAS UNCERTAINTY WAS BUILT FROM
HEADER_RON = 4.0


@pytest.mark.parametrize(
    ("measuredRawRon", "expectedFill"),
    [
        (2.0, 2.0),
        (None, MEAN_FRAME_RON),
        (float("nan"), MEAN_FRAME_RON),
        (float("inf"), MEAN_FRAME_RON),
        (0.0, MEAN_FRAME_RON),
        (-1.0, MEAN_FRAME_RON),
    ],
    ids=[
        "raw-ron-measured",
        "no-raw-pair-falls-back-to-mean-frame-ron",
        "nan-raw-ron-falls-back-to-mean-frame-ron",
        "inf-raw-ron-falls-back-to-mean-frame-ron",
        "zero-raw-ron-falls-back-to-mean-frame-ron",
        "negative-raw-ron-falls-back-to-mean-frame-ron",
    ],
)
def test_master_bias_produce_product_runs_collaborators_and_records_product(
    measuredRawRon: float | None,
    expectedFill: float,
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Master-bias orchestration returns its path and records its FITS product."""
    rawFrames = [synthetic_ccd(seed=1), synthetic_ccd(seed=2)]
    noiseFrame = synthetic_ccd(seed=3, prepared=True)
    stackedFrame = noiseFrame.copy()
    # THE MASTER RON IS THE SPREAD OF THE PIXELS THE STACK DID NOT MASK (DY-1249)
    expectedMasterRon = float(np.ma.std(np.ma.array(stackedFrame.data, mask=stackedFrame.mask)))
    unmaskedBefore = stackedFrame.uncertainty.array[~stackedFrame.mask].copy()
    recipe = bare_recipe(
        soxs_mbias,
        log,
        arm="VIS",
        kw=lambda keyword: "DATE-OBS" if keyword == "DATE_OBS" else keyword,
        detectorParams={"ron": HEADER_RON},
        inputFrames=FakeFrameCollection(ccdFrames=rawFrames),
        recipeName="soxs-mbias",
        settings=pipeline_settings(tmp_path),
        workspaceRootPath=str(tmp_path),
        qc=qc_table(),
    )
    originalQc = recipe.qc.copy(deep=True)
    recipe.products = _empty_products()
    recipe.qcDir = str(tmp_path)
    recipe.recipeSettings = {"frame-clipping-sigma": 3, "frame-clipping-iterations": 3}
    productPath = tmp_path / "MASTER_BIAS_VIS.fits"
    calls: list[str] = []
    qcArguments: dict[str, object] = {}
    expectedAddedQc = {
        "qc_periodic_pattern_noise": qc_row(
            recipeName="soxs-mbias",
            name="BIAS PATTERN",
            value=0.4,
            unit="electron",
            comment="Synthetic periodic pattern amplitude",
        ),
        "qc_ron": qc_row(
            recipeName="soxs-mbias",
            name="MASTER RON",
            value=1.2,
            unit="electron",
            comment="Synthetic master read noise",
        ),
        "qc_bias_structure": qc_row(
            recipeName="soxs-mbias",
            name="BIAS STRUCTURE",
            value=0.8,
            unit="electron",
            comment="Synthetic bias structure",
        ),
        "generic_quality_checks": qc_row(
            recipeName="soxs-mbias",
            name="BADPIX NUM",
            value=5,
            unit="",
            comment="Synthetic bad-pixel count",
        ),
        "qc_median_flux_level": qc_row(
            recipeName="soxs-mbias",
            name="MEDIAN FLUX",
            value=100.0,
            unit="electron",
            comment="Synthetic median bias level",
        ),
    }

    def fake_subtract(frame: object) -> tuple[float, float, object]:
        assert any(frame is rawFrame for rawFrame in rawFrames)
        return 100.0, 3.0, noiseFrame.copy()

    def fake_stack(**kwargs: object) -> object:
        assert len(kwargs["frames"]) == 2
        assert kwargs["recipe"] == "soxs_mbias"
        assert kwargs["post_stack_clipping"] is True
        calls.append("stack")
        return stackedFrame

    monkeypatch.setattr(recipe, "subtract_mean_flux_level", fake_subtract)
    monkeypatch.setattr(recipe, "clip_and_stack", fake_stack)

    def append_qc(methodName: str, *args: object, **kwargs: object) -> None:
        calls.append(methodName)
        qcArguments[methodName] = {"args": args, **kwargs}
        recipe.qc = pd.concat([recipe.qc, expectedAddedQc[methodName]], ignore_index=True)

    monkeypatch.setattr(
        recipe,
        "qc_periodic_pattern_noise",
        lambda *args, **kwargs: append_qc("qc_periodic_pattern_noise", *args, **kwargs),
    )

    def fake_qc_ron(*args: object, **kwargs: object) -> tuple[float | None, float]:
        append_qc("qc_ron", *args, **kwargs)
        return measuredRawRon, kwargs["masterRon"]

    monkeypatch.setattr(recipe, "qc_ron", fake_qc_ron)
    monkeypatch.setattr(
        recipe,
        "qc_bias_structure",
        lambda *args, **kwargs: append_qc("qc_bias_structure", *args, **kwargs),
    )

    def fake_median_qc(*args: object, **kwargs: object) -> float:
        append_qc("qc_median_flux_level", *args, **kwargs)
        return 100.0

    monkeypatch.setattr(recipe, "qc_median_flux_level", fake_median_qc)

    def fake_update_fits_keywords(**kwargs: object) -> None:
        assert kwargs["frame"] is stackedFrame
        assert kwargs["frame"].header["DATE-OBS"] == "2024-01-02T03:04:05.678"
        assert set(kwargs) == {"frame"}
        assert "DATANCOM" not in kwargs["frame"].header
        calls.append("update_fits_keywords")

    def fake_write(**kwargs: object) -> str:
        assert kwargs["frame"] is stackedFrame
        assert kwargs["filedir"] == recipe.workspaceRootPath
        assert kwargs["filename"] is False
        assert kwargs["overwrite"] is True
        calls.append("write")
        return str(productPath)

    monkeypatch.setattr(recipe, "update_fits_keywords", fake_update_fits_keywords)
    biasModule = import_module("soxspipe.recipes.soxs_mbias")

    def fake_generic_quality_checks(**kwargs: object) -> pd.DataFrame:
        assert kwargs == {
            "log": log,
            "frame": stackedFrame,
            "settings": recipe.settings,
            "recipeName": "soxs-mbias",
            "qcTable": recipe.qc,
        }
        calls.append("generic_quality_checks")
        return pd.concat(
            [kwargs["qcTable"], expectedAddedQc["generic_quality_checks"]],
            ignore_index=True,
        )

    monkeypatch.setattr(
        biasModule,
        "generic_quality_checks",
        fake_generic_quality_checks,
    )
    monkeypatch.setattr(
        recipe,
        "_write",
        fake_write,
    )
    monkeypatch.setattr(
        recipe,
        "report_output",
        lambda: calls.append("report") or recipe.qc,
    )
    monkeypatch.setattr(recipe, "clean_up", lambda: calls.append("clean_up"))
    realPlot = recipe.plot_bias_distribution_qc

    def recording_plot(*args: object, **kwargs: object) -> str:
        calls.append("plot_bias_distribution_qc")
        return realPlot(*args, **kwargs)

    monkeypatch.setattr(recipe, "plot_bias_distribution_qc", recording_plot)

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == str(productPath)
    assert returnedQc is recipe.qc
    pd.testing.assert_frame_equal(
        returnedQc.reset_index(drop=True),
        pd.concat(
            [
                originalQc,
                expectedAddedQc["qc_periodic_pattern_noise"],
                expectedAddedQc["qc_ron"],
                expectedAddedQc["qc_bias_structure"],
                expectedAddedQc["generic_quality_checks"],
                expectedAddedQc["qc_median_flux_level"],
            ],
            ignore_index=True,
        ),
    )
    assert qcArguments["qc_periodic_pattern_noise"] == {
        "args": (),
        "frames": recipe.inputFrames,
    }
    ronArgs = qcArguments["qc_ron"]
    assert ronArgs["args"] == ()
    assert ronArgs["frameType"] == "MBIAS"
    assert ronArgs["frameName"] == "master bias"
    assert ronArgs["masterFrame"] is stackedFrame
    assert "rawRon" not in ronArgs
    assert ronArgs["masterRon"] == pytest.approx(expectedMasterRon)
    # THE MASKED PIXEL OF THE STACK TAKES THE MEASURED RAW RON, OR THE MEAN FRAME RON IF NONE WAS MEASURED
    assert stackedFrame.uncertainty.array[0, 0] == pytest.approx(expectedFill)
    # THE UNMASKED PIXELS FOLLOW THE MEASURED RAW RON, OR KEEP THE HEADER-BASED VALUE IF NONE WAS MEASURED (DY-2438)
    isRawRonUsable = measuredRawRon is not None and np.isfinite(measuredRawRon) and measuredRawRon > 0
    ronScale = measuredRawRon / HEADER_RON if isRawRonUsable else 1.0
    assert stackedFrame.uncertainty.array[~stackedFrame.mask] == pytest.approx(unmaskedBefore * ronScale)
    assert stackedFrame.header["DATANCOM"] == len(rawFrames)
    assert qcArguments["qc_bias_structure"] == {
        "args": (stackedFrame,),
    }
    medianArgs = qcArguments["qc_median_flux_level"]
    assert medianArgs == {
        "args": (),
        "frame": stackedFrame,
        "frameType": "MBIAS",
        "frameName": "master bias",
        "medianFlux": pytest.approx(100.0),
    }
    plotRow = recipe.products.iloc[-2]
    assert plotRow["product_label"] == "BIAS_DISTRIBUTION_QC_PLOT"
    assert plotRow["label"] == "QC"
    assert plotRow["file_type"] == "PDF"
    assert Path(plotRow["file_path"]).read_bytes().startswith(b"%PDF")
    _assert_product_row(
        recipe.products.iloc[-1],
        recipeName="soxs-mbias",
        productLabel="MBIAS",
        fileType="FITS",
        productPath=productPath,
        description="VIS Master bias frame",
    )
    assert calls == [
        "stack",
        "qc_periodic_pattern_noise",
        "qc_ron",
        "qc_bias_structure",
        "generic_quality_checks",
        "qc_median_flux_level",
        "update_fits_keywords",
        "write",
        "plot_bias_distribution_qc",
        "report",
        "clean_up",
    ]


@pytest.mark.parametrize(
    ("measuredRawRon", "expectedFill"),
    [(2.0, 2.0), (None, MEAN_FRAME_RON)],
    ids=["raw-ron-measured", "no-raw-pair-falls-back-to-mean-frame-ron"],
)
def test_master_dark_produce_product_preserves_qc_and_records_product(
    measuredRawRon: float | None,
    expectedFill: float,
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Master-dark orchestration returns the written path and product metadata."""
    rawFrames = [synthetic_ccd(seed=21), synthetic_ccd(seed=22)]
    noiseFrame = synthetic_ccd(seed=23, prepared=True)
    stackedFrame = noiseFrame.copy()
    recipe = bare_recipe(
        soxs_mdark,
        log,
        arm="VIS",
        kw=lambda keyword: "DATE-OBS" if keyword == "DATE_OBS" else keyword,
        detectorParams={},
        inputFrames=FakeFrameCollection(ccdFrames=rawFrames),
        recipeName="soxs-mdark",
        settings=pipeline_settings(tmp_path),
        workspaceRootPath=str(tmp_path),
        recipeSettings={"frame-clipping-sigma": 3, "frame-clipping-iterations": 3},
        qc=qc_table(),
    )
    originalQc = recipe.qc.copy(deep=True)
    recipe.products = _empty_products()
    productPath = tmp_path / "MASTER_DARK_VIS.fits"
    calls: list[str] = []
    genericQc = qc_row(
        recipeName="soxs-mdark",
        name="HOTPIX NUM",
        value=4,
        unit="",
        comment="Synthetic hot-pixel count",
    )
    medianQc = qc_row(
        recipeName="soxs-mdark",
        name="MEDIAN FLUX",
        value=95.0,
        unit="electron",
        comment="Synthetic median dark level",
    )
    ronQc = qc_row(
        recipeName="soxs-mdark",
        name="MASTER RON",
        value=1.0,
        unit="electron",
        comment="Synthetic master dark read noise",
    )

    def fake_subtract(frame: object) -> tuple[float, float, object]:
        assert any(frame is rawFrame for rawFrame in rawFrames)
        return 95.0, 3.0, noiseFrame.copy()

    def fake_stack(**kwargs: object) -> object:
        assert len(kwargs["frames"]) == 2
        assert kwargs["recipe"] == "soxs_mdark"
        assert kwargs["post_stack_clipping"] is True
        calls.append("stack")
        return stackedFrame

    monkeypatch.setattr(recipe, "subtract_mean_flux_level", fake_subtract)
    monkeypatch.setattr(recipe, "clip_and_stack", fake_stack)
    monkeypatch.setattr(
        recipe,
        "qc_median_flux_level",
        lambda **kwargs: (
            calls.append("median_qc"),
            setattr(
                recipe,
                "qc",
                pd.concat([recipe.qc, medianQc], ignore_index=True),
            ),
            95.0,
        )[-1],
    )
    monkeypatch.setattr(
        recipe,
        "qc_ron",
        lambda **kwargs: (
            calls.append("ron_qc"),
            setattr(
                recipe,
                "qc",
                pd.concat([recipe.qc, ronQc], ignore_index=True),
            ),
            (measuredRawRon, 1.0),
        )[-1],
    )

    def fake_update_fits_keywords(**kwargs: object) -> None:
        assert kwargs["frame"] is stackedFrame
        assert kwargs["frame"].header["DATE-OBS"] == "2024-01-02T03:04:05.678"
        assert set(kwargs) == {"frame"}
        assert "DATANCOM" not in kwargs["frame"].header
        calls.append("keywords")

    def fake_write(**kwargs: object) -> str:
        assert kwargs["frame"] is stackedFrame
        assert kwargs["filedir"] == recipe.workspaceRootPath
        assert kwargs["filename"] is False
        assert kwargs["overwrite"] is True
        calls.append("write")
        return str(productPath)

    def fake_plot(**kwargs: object) -> None:
        assert kwargs["masterFrame"] is stackedFrame
        assert kwargs["productPath"] == str(productPath)
        assert kwargs["rawRon"] == measuredRawRon
        assert kwargs["masterRon"] == 1.0
        assert kwargs["masterMedianFluxLevel"] == 95.0
        assert kwargs["rawFrameSample"]["frameRon"] == 3.0
        assert kwargs["rawFrameSample"]["frameLevel"] == 95.0
        # THE MASTER DARK IS RECORDED AFTER THE PLOT, SO IT STAYS THE LAST PRODUCT
        assert recipe.products.empty
        calls.append("plot")

    monkeypatch.setattr(recipe, "update_fits_keywords", fake_update_fits_keywords)
    monkeypatch.setattr(recipe, "plot_dark_distribution_qc", fake_plot)
    darkModule = import_module("soxspipe.recipes.soxs_mdark")
    monkeypatch.setattr(
        darkModule,
        "generic_quality_checks",
        lambda **kwargs: (
            calls.append("generic_qc"),
            pd.concat([kwargs["qcTable"], genericQc], ignore_index=True),
        )[-1],
    )
    monkeypatch.setattr(
        recipe,
        "_write",
        fake_write,
    )
    monkeypatch.setattr(
        recipe,
        "report_output",
        lambda: calls.append("report") or recipe.qc,
    )
    monkeypatch.setattr(recipe, "clean_up", lambda: calls.append("clean_up"))

    # THE RECIPE READS THE CLOCK THROUGH THE NAME IT IMPORTED, SO PATCHING
    # THAT NAME RECORDS EVERY READ AND WOULD CATCH A SECOND ONE.
    clockReads: list[str] = []

    def fake_utcnow_string() -> str:
        clockReads.append("2024-01-02T03:04:05")
        return "2024-01-02T03:04:05"

    monkeypatch.setattr(darkModule, "utcnow_string", fake_utcnow_string)

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == str(productPath)
    assert returnedQc is recipe.qc
    pd.testing.assert_frame_equal(
        returnedQc.reset_index(drop=True),
        pd.concat([originalQc, genericQc, medianQc, ronQc], ignore_index=True),
    )
    assert stackedFrame.uncertainty.array[0, 0] == pytest.approx(expectedFill)
    assert stackedFrame.header["DATANCOM"] == len(rawFrames)
    _assert_product_row(
        recipe.products.iloc[-1],
        recipeName="soxs-mdark",
        productLabel="MDARK",
        fileType="FITS",
        productPath=productPath,
        description="VIS Master dark frame",
    )
    # THE RENDERED FORMAT HOLDS WHATEVER MINTS THE TIMESTAMP, AND THE CLOCK
    # STUB BELOW PINS THAT THE RECIPE READS IT EXACTLY ONCE, WHICH IS WHAT A
    # FORMAT ASSERTION ALONE CANNOT CATCH.
    assert re.fullmatch(
        r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}",
        recipe.products.iloc[-1]["reduction_date_utc"],
    )
    assert clockReads == ["2024-01-02T03:04:05"]
    assert recipe.products.iloc[-1]["reduction_date_utc"] == "2024-01-02T03:04:05"
    assert calls == [
        "stack",
        "generic_qc",
        "median_qc",
        "ron_qc",
        "keywords",
        "write",
        "plot",
        "report",
        "clean_up",
    ]


def test_single_lamp_master_flat_records_stable_product_and_preserves_qc(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A single-lamp flat follows the public production workflow."""
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_VIS.fits", seed=31)
    flatFrame = synthetic_ccd(seed=32, prepared=True)
    firstStack = synthetic_ccd(seed=33, prepared=True)
    secondStack = synthetic_ccd(seed=34, prepared=True)
    maskedFrame = synthetic_ccd(seed=35, prepared=True)
    productPath = tmp_path / "MASTER_FLAT_VIS.fits"
    recipe = bare_recipe(
        soxs_mflat,
        log,
        arm="VIS",
        inst="soxs",
        kw=lambda keyword: "DATE-OBS" if keyword == "DATE_OBS" else keyword,
        inputFrames=FakeFrameCollection(filePathsByToken={"ORDER_TAB_VIS": [str(orderPath)]}),
        recipeName="soxs-mflat",
        settings=pipeline_settings(tmp_path),
        recipeSettings={"subtract_background": False},
        sofName="MASTER_FLAT_VIS",
        startNightDate="2024-01-02",
        binRatioX=1,
        binRatioY=1,
        calibratedFlatFiles=["flat-1.fits"],
        dFlatFiles=[],
        qFlatFiles=[],
        domeFlatFiles=[],
        qc=qc_table(),
    )
    originalQc = recipe.qc.copy(deep=True)
    recipe.products = _empty_products()
    calls: list[str] = []
    normaliseCount = 0
    stackCount = 0
    keywordCount = 0
    writeCount = 0
    qcArguments: dict[str, dict[str, object]] = {}
    maskQc = qc_row(
        recipeName="soxs-mflat",
        name="LOW SENS PIX",
        value=7,
        unit="pixel",
        comment="Synthetic low-sensitivity pixel count",
    )
    genericQc = qc_row(
        recipeName="soxs-mflat",
        name="COLDPIX NUM",
        value=6,
        unit="",
        comment="Synthetic cold-pixel count",
    )
    spectroscopicQc = qc_row(
        recipeName="soxs-mflat",
        name="ORDER MEDIAN",
        value=99.5,
        unit="electron",
        comment="Synthetic order median flux",
    )

    monkeypatch.setattr(
        recipe,
        "calibrate_frame_set",
        lambda: calls.append("calibrate") or ([flatFrame], [], [], []),
    )

    def fake_normalise(*args: object, **kwargs: object) -> list[object]:
        nonlocal normaliseCount
        assert args[0] == [flatFrame]
        assert kwargs["orderTablePath"] == str(orderPath)
        assert kwargs["lamp"] == ""
        assert kwargs["frameNames"] == ["flat-1.fits"]
        if normaliseCount == 0:
            assert "firstPassMasterFlat" not in kwargs
        else:
            assert kwargs["firstPassMasterFlat"] is firstStack
        normaliseCount += 1
        calls.append("normalise")
        return [flatFrame.copy()]

    def fake_stack(**kwargs: object) -> object:
        nonlocal stackCount
        assert len(kwargs["frames"]) == 1
        assert kwargs["recipe"] == "soxs_mflat"
        assert kwargs["ignore_input_masks"] is False
        assert kwargs["post_stack_clipping"] is False
        result = firstStack if stackCount == 0 else secondStack
        stackCount += 1
        calls.append("stack")
        return result

    def fake_update_fits_keywords(**kwargs: object) -> None:
        nonlocal keywordCount
        expectedFrame = secondStack if keywordCount == 0 else maskedFrame
        assert kwargs["frame"] is expectedFrame
        assert kwargs["frame"].header["DATE-OBS"] == "2024-01-02T03:04:05.678"
        if keywordCount == 0:
            assert kwargs["rawFrames"] == ["flat-1.fits"]
        else:
            assert set(kwargs) == {"frame"}
        keywordCount += 1
        calls.append("keywords")

    monkeypatch.setattr(recipe, "normalise_flats", fake_normalise)
    monkeypatch.setattr(recipe, "clip_and_stack", fake_stack)
    monkeypatch.setattr(recipe, "update_fits_keywords", fake_update_fits_keywords)

    def fake_mask(**kwargs: object) -> tuple[object, pd.DataFrame]:
        assert kwargs["frame"] is secondStack
        assert kwargs["orderTablePath"] == str(orderPath)
        assert kwargs["returnMedianOrderFlux"] is True
        assert kwargs["writeQC"] is True
        calls.append("mask")
        recipe.qc = pd.concat([recipe.qc, maskQc], ignore_index=True)
        return maskedFrame, pd.DataFrame({"order": [10], "medianFlux": [100.0]})

    monkeypatch.setattr(recipe, "mask_low_sens_pixels", fake_mask)

    def fake_write(*args: object, **kwargs: object) -> str:
        nonlocal writeCount
        assert args[0].header["DATE-OBS"] == maskedFrame.header["DATE-OBS"]
        assert args[0].shape == maskedFrame.shape
        assert args[1] == recipe.settings["workspace-root-dir"]
        assert kwargs["overwrite"] is True
        if writeCount == 0:
            assert kwargs["filename"] == "MASTER_FLAT_VIS.fits"
        else:
            assert args[0] is maskedFrame
            assert "filename" not in kwargs
        writeCount += 1
        calls.append("write")
        return str(productPath)

    monkeypatch.setattr(recipe, "_write", fake_write)
    monkeypatch.setattr(
        recipe,
        "report_output",
        lambda: calls.append("report") or recipe.qc,
    )
    monkeypatch.setattr(recipe, "clean_up", lambda: calls.append("clean_up"))

    class FakeEdges:
        def __init__(self, **kwargs: object) -> None:
            assert kwargs["flatFrame"] is secondStack
            assert kwargs["orderCentreTable"] == str(orderPath)
            assert kwargs["settings"] is recipe.settings
            assert kwargs["qcTable"] is recipe.qc
            assert kwargs["productsTable"] is recipe.products
            calls.append("edges")

        def get(self) -> tuple[Any, Any, pd.DataFrame]:
            calls.append("edge_get")
            products = product_table().iloc[0:0].copy()
            products.loc[0] = {
                "soxspipe_recipe": "soxs-mflat",
                "product_label": "ORDER_LOC",
                "file_name": orderPath.name,
                "file_type": "FITS",
                "obs_date_utc": "2024-01-02T03:04:05.678",
                "reduction_date_utc": "2024-01-02T04:05:06.789",
                "product_desc": "Synthetic order locations",
                "file_path": str(orderPath),
                "label": "PROD",
            }
            return (
                products,
                recipe.qc.copy(deep=True),
                pd.DataFrame({"order": [10], "count": [32]}),
            )

    flatModule = import_module("soxspipe.recipes.soxs_mflat")
    monkeypatch.setattr(flatModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(flatModule, "detect_order_edges", FakeEdges)
    monkeypatch.setattr(
        flatModule,
        "unpack_order_table",
        lambda **kwargs: (pd.DataFrame(), pd.DataFrame(), pd.DataFrame()),
    )

    def fake_generic_qc(**kwargs: object) -> pd.DataFrame:
        assert kwargs["qcTable"] is recipe.qc
        calls.append("generic_qc")
        qcArguments["generic_qc"] = kwargs
        return pd.concat([kwargs["qcTable"], genericQc], ignore_index=True)

    def fake_spectroscopic_qc(**kwargs: object) -> pd.DataFrame:
        assert kwargs["qcTable"] is recipe.qc
        calls.append("spectroscopic_qc")
        qcArguments["spectroscopic_qc"] = kwargs
        return pd.concat([kwargs["qcTable"], spectroscopicQc], ignore_index=True)

    monkeypatch.setattr(flatModule, "generic_quality_checks", fake_generic_qc)
    monkeypatch.setattr(
        flatModule,
        "spectroscopic_image_quality_checks",
        fake_spectroscopic_qc,
    )

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == str(productPath)
    assert returnedQc is recipe.qc
    expectedQc = pd.concat([originalQc, maskQc, originalQc, genericQc, spectroscopicQc], ignore_index=True)
    pd.testing.assert_frame_equal(recipe.qc.iloc[: len(expectedQc)].reset_index(drop=True), expectedQc)
    # A SOXS VIS MASTER FLAT ENDS WITH THE TWO SATURATED-FLAT QCS: THE SYNTHETIC FLAT HAS NO SATURATION RECORD (DY-2749)
    saturationQc = recipe.qc.iloc[len(expectedQc) :]
    assert saturationQc["qc_name"].tolist() == ["N SATURATED FLATS", "N SATURATED ORDER PIX"]
    assert saturationQc["qc_value"].tolist() == [0.0, 0.0]
    genericArgs = qcArguments["generic_qc"]
    assert genericArgs["frame"] is maskedFrame
    assert genericArgs["settings"] is recipe.settings
    assert genericArgs["recipeName"] == "soxs-mflat"
    assert genericArgs["qcTable"] is not recipe.qc
    pd.testing.assert_frame_equal(
        genericArgs["qcTable"].reset_index(drop=True),
        pd.concat([originalQc, maskQc, originalQc], ignore_index=True),
    )
    spectroscopicArgs = qcArguments["spectroscopic_qc"]
    assert spectroscopicArgs["frame"] is maskedFrame
    assert spectroscopicArgs["settings"] is recipe.settings
    assert spectroscopicArgs["recipeName"] == "soxs-mflat"
    assert spectroscopicArgs["orderTablePath"] == str(orderPath)
    pd.testing.assert_frame_equal(
        spectroscopicArgs["qcTable"].reset_index(drop=True),
        pd.concat([originalQc, maskQc, originalQc, genericQc], ignore_index=True),
    )
    _assert_product_row(
        recipe.products.loc[recipe.products["product_label"] == "ORDER_LOC"].iloc[0],
        recipeName="soxs-mflat",
        productLabel="ORDER_LOC",
        fileType="FITS",
        productPath=orderPath,
        description="Synthetic order locations",
    )
    _assert_product_row(
        recipe.products.iloc[-1],
        recipeName="soxs-mflat",
        productLabel="MFLAT",
        fileType="FITS",
        productPath=productPath,
        description="VIS master spectroscopic flat frame",
    )
    assert calls == [
        "calibrate",
        "normalise",
        "stack",
        "normalise",
        "stack",
        "keywords",
        "edges",
        "edge_get",
        "mask",
        "write",
        "keywords",
        "write",
        "generic_qc",
        "spectroscopic_qc",
        "report",
        "clean_up",
    ]


def test_multi_lamp_master_flat_stitches_independent_lamp_products(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Three lamp sets produce tagged flats before the public UV stitch step.

    The un-tagged lamp is given two distinguishable frames, named
    ``flat-1.fits`` and ``flat-2.fits`` in that order, so the ``frameNames``
    kwarg forwarded to `normalise_flats` proves per-frame index alignment,
    not just that the kwarg is forwarded at all -- a reversed or off-by-one
    mapping would fail the assertion below (DY-128 finding 2).
    """
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_VIS.fits", seed=81)
    productPath = tmp_path / "MASTER_FLAT_VIS.fits"
    frames = [synthetic_ccd(seed=seed, prepared=True) for seed in range(82, 86)]
    recipe = bare_recipe(
        soxs_mflat,
        log,
        arm="VIS",
        inst="soxs",
        kw=lambda keyword: "DATE-OBS" if keyword == "DATE_OBS" else keyword,
        inputFrames=FakeFrameCollection(filePathsByToken={"ORDER_TAB_VIS": [str(orderPath)]}),
        recipeName="soxs-mflat",
        settings=pipeline_settings(tmp_path),
        recipeSettings={"subtract_background": False},
        sofName="MASTER_FLAT_VIS",
        startNightDate="2024-01-02",
        binRatioX=1,
        binRatioY=1,
        calibratedFlatFiles=["flat-1.fits", "flat-2.fits"],
        dFlatFiles=["dorderdef.fits"],
        qFlatFiles=["qorderdef.fits"],
        domeFlatFiles=[],
        qc=qc_table(),
        products=_empty_products(),
    )
    calls: list[tuple[str, str]] = []
    normaliseCalls = 0

    monkeypatch.setattr(
        recipe,
        "calibrate_frame_set",
        lambda: ([frames[0], frames[1]], [frames[2]], [frames[3]], []),
    )

    def fake_normalise(*args: object, **kwargs: object) -> list[object]:
        nonlocal normaliseCalls
        lamp = str(kwargs["lamp"])
        calls.append(("normalise", lamp))
        expectedFrames = {
            "": [frames[0], frames[1]],
            "_DLAMP": [frames[2]],
            "_QLAMP": [frames[3]],
        }[lamp]
        assert args[0] == expectedFrames
        assert kwargs["orderTablePath"] == str(orderPath)
        # THE UN-TAGGED LAMP HAS TWO DISTINGUISHABLE FRAMES, SO THIS PROVES
        # frameNames IS INDEX-ALIGNED WITH ITS FRAMES, NOT JUST FORWARDED
        expectedFrameNames = {
            "": ["flat-1.fits", "flat-2.fits"],
            "_DLAMP": ["dorderdef.fits"],
            "_QLAMP": ["qorderdef.fits"],
        }[lamp]
        assert kwargs["frameNames"] == expectedFrameNames
        if normaliseCalls % 2:
            assert "firstPassMasterFlat" in kwargs
        else:
            assert "firstPassMasterFlat" not in kwargs
        normaliseCalls += 1
        return [frame.copy() for frame in expectedFrames]

    monkeypatch.setattr(recipe, "normalise_flats", fake_normalise)
    monkeypatch.setattr(
        recipe,
        "clip_and_stack",
        lambda **kwargs: kwargs["frames"][0].copy(),
    )
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **kwargs: None)
    monkeypatch.setattr(
        recipe,
        "mask_low_sens_pixels",
        lambda **kwargs: (
            kwargs["frame"].copy(),
            pd.DataFrame({"order": [10], "medianFlux": [100.0]}),
        ),
    )
    monkeypatch.setattr(recipe, "_write", lambda *args, **kwargs: str(productPath))
    monkeypatch.setattr(recipe, "report_output", lambda: recipe.qc)
    monkeypatch.setattr(recipe, "clean_up", lambda: None)

    def fake_stitch(medianFlux: pd.DataFrame, *, orderTablePath: str) -> object:
        assert orderTablePath == str(orderPath)
        assert set(medianFlux.columns) == {"order", "_DLAMP", "_QLAMP"}
        calls.append(("stitch", ""))
        return frames[0].copy()

    monkeypatch.setattr(recipe, "stitch_uv_mflats", fake_stitch)
    flatModule = import_module("soxspipe.recipes.soxs_mflat")
    monkeypatch.setattr(flatModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(
        flatModule,
        "unpack_order_table",
        lambda **kwargs: (pd.DataFrame(), pd.DataFrame(), pd.DataFrame()),
    )
    monkeypatch.setattr(
        flatModule,
        "generic_quality_checks",
        lambda **kwargs: kwargs["qcTable"],
    )
    monkeypatch.setattr(
        flatModule,
        "spectroscopic_image_quality_checks",
        lambda **kwargs: kwargs["qcTable"],
    )

    class FakeEdges:
        def __init__(self, **kwargs: object) -> None:
            self.tag = str(kwargs["tag"])
            calls.append(("edges", self.tag))

        def get(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
            label = f"ORDER_LOC{self.tag}"
            products = recipe.products.copy()
            products.loc[len(products)] = {
                "soxspipe_recipe": recipe.recipeName,
                "product_label": label,
                "file_name": orderPath.name,
                "file_type": "FITS",
                "obs_date_utc": "2024-01-02T03:04:05.678",
                "reduction_date_utc": "2024-01-02T04:05:06.789",
                "product_desc": "Synthetic order locations",
                "file_path": str(orderPath),
                "label": "PROD",
            }
            return products, recipe.qc.copy(), pd.DataFrame({"order": [10], "count": [32]})

    monkeypatch.setattr(flatModule, "detect_order_edges", FakeEdges)

    returnedPath, returnedQc = recipe.produce_product()

    assert returnedPath == str(productPath)
    assert returnedQc is recipe.qc
    assert calls == [
        ("normalise", ""),
        ("normalise", ""),
        ("edges", ""),
        ("normalise", "_DLAMP"),
        ("normalise", "_DLAMP"),
        ("edges", "_DLAMP"),
        ("normalise", "_QLAMP"),
        ("normalise", "_QLAMP"),
        ("edges", "_QLAMP"),
        ("stitch", ""),
    ]
    assert set(recipe.products["product_label"]) == {
        "ORDER_LOC",
        "ORDER_LOC_DLAMP",
        "ORDER_LOC_QLAMP",
        "MFLAT",
    }
