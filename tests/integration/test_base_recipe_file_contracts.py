"""Synthetic FITS contracts owned by the base recipe."""

from __future__ import annotations

import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData

from soxspipe.commonutils import keyword_lookup
from soxspipe.recipes import base_recipe
from tests.factories import (
    lzw_compressed_fits,
    pipeline_settings,
    prepared_fits,
    raw_fits,
    synthetic_ccd,
)
from tests.factories.bare_recipes import bare_recipe

pytestmark = pytest.mark.integration


def _recipe(tmp_path: Path, log: object) -> base_recipe:
    settings = pipeline_settings(tmp_path)
    return bare_recipe(
        base_recipe,
        log,
        settings=settings,
        kw=keyword_lookup(log=log, settings=settings).get,
        qc=__import__("pandas").DataFrame(columns=["qc_name", "qc_value", "qc_comment", "to_header"]),
        sofName=False,
        startNightDate="2024-01-02",
        recipeName="soxs-mbias",
        outDir=str(tmp_path / "prepared"),
        workspaceRootPath=str(tmp_path),
        inst="xsh",
    )


def test_update_fits_keywords_records_recipe_provenance(
    log: object,
    tmp_path: Path,
) -> None:
    """Recipe outputs retain stable product, provenance, and parameter cards."""
    calibrationPath = tmp_path / "MASTER_DARK_VIS.fits"
    calibrationPath.write_bytes(b"synthetic calibration")
    inventory = pd.DataFrame(
        [
            {
                "filename": "raw-science_pre.fits",
                "TYPE": "BIAS",
                "ARM": "VIS",
                "ESO PRO TYPE": float("nan"),
                "ESO PRO CATG": None,
                "file": str(tmp_path / "raw-science_pre.fits"),
            },
            {
                "filename": calibrationPath.name,
                "TYPE": "DARK",
                "ARM": "VIS",
                "ESO PRO TYPE": "REDUCED",
                "ESO PRO CATG": "MASTER_DARK_VIS",
                "file": str(calibrationPath),
            },
        ]
    )
    recipe = bare_recipe(
        base_recipe,
        log,
        arm="VIS",
        kw=keyword_lookup(log=log, settings={"instrument": "soxs"}).get,
        detectorParams={},
        imageType="BIAS",
        recipeName="soxs-mbias",
        settings=pipeline_settings(
            tmp_path,
            overrides={
                "soxs-mbias": {
                    "frame-clipping-sigma": 3.0,
                    "stacking": {"method": "median"},
                }
            },
        ),
    )
    recipe.recipeSettings = recipe.get_recipe_settings()
    recipe.rawFrames = type(
        "SyntheticRawFrames",
        (),
        {"to_pandas": lambda self: inventory.copy(deep=True)},
    )()
    outputFrame = synthetic_ccd(seed=101, prepared=True)

    recipe.update_fits_keywords(outputFrame, rawFrames=["raw-science.fits"])

    header = outputFrame.header
    assert header["ESO SEQ ARM"] == "VIS"
    assert header["ESO PRO TYPE"] == "REDUCED"
    assert header["ESO PRO CATG"] == "MASTER_BIAS_VIS"
    assert header["ESO PRO TECH"] == "IMAGE"
    assert header["ESO PRO REC1 ID"] == "soxs-mbias"
    assert str(header["ESO PRO REC1 PIPE ID"]).startswith("soxspipe/v")
    assert header["ESO PRO REC1 RAW1 NAME"] == "raw-science.fits"
    assert header["ESO PRO REC1 RAW1 CATG"] == "BIAS_VIS"
    assert header["ESO PRO REC1 CAL1 NAME"] == calibrationPath.name
    assert header["ESO PRO REC1 CAL1 CATG"] == "MASTER_DARK_VIS"
    assert header["ESO PRO REC1 CAL1 DATAMD5"] == "70237715eb696d0cf9dc67431f353b44"
    assert header["ESO PRO REC1 PARAM1 NAME"] == "frame-clipping-sigma"
    assert header["ESO PRO REC1 PARAM1 VALUE"] == 3.0
    assert header["ESO PRO REC1 PARAM2 NAME"] == "method"
    assert header["ESO PRO REC1 PARAM2 VALUE"] == "median"


def _prepare_frames_recipe(tmp_path: Path, log: object) -> base_recipe:
    """Build a recipe whose `prepare_frames` can run with a stubbed `_prepare_single_frame`."""
    recipe = _recipe(tmp_path, log)
    recipe.settings = pipeline_settings(
        tmp_path,
        overrides={
            "summary-keys": {
                "default": [
                    "MJDOBS",
                    "SEQ_ARM",
                    "DPR_TYPE",
                    "LAMP1",
                    "LAMP2",
                    "LAMP3",
                    "LAMP4",
                    "LAMP5",
                    "LAMP6",
                    "LAMP7",
                ],
                "verbose": [],
                "nodding_extras": [],
            },
            "soxs-mbias": {"use_lacosmic": False},
        },
    )
    recipe.kw = keyword_lookup(log=log, settings=recipe.settings).get
    recipe.recipeSettings = {"use_lacosmic": False}
    recipe.cosmicRayMasks = []
    recipe.verbose = False
    recipe.arm = "VIS"
    return recipe


def test_prepare_frames_preserves_processing_order_then_sorts_by_observation_time(
    tmp_path: Path,
    log: object,
) -> None:
    recipe = _prepare_frames_recipe(tmp_path, log)
    laterPath = prepared_fits(tmp_path / "later.fits", seed=2)
    earlierPath = prepared_fits(tmp_path / "earlier.fits", seed=1)
    fits.setval(laterPath, recipe.kw("MJDOBS"), value=60_001.0)
    fits.setval(earlierPath, recipe.kw("MJDOBS"), value=60_000.0)
    sourcePaths = [str(laterPath), str(earlierPath)]
    recipe.inputFrames = SimpleNamespace(files_filtered=lambda include_path: sourcePaths.copy())
    processedPaths: list[str] = []
    steps: list[str] = []

    def prepare(frame: str, save: bool) -> str:
        processedPaths.append(frame)
        steps.append("prepare")
        return frame

    recipe._prepare_single_frame = prepare
    recipe._write_cosmic_ray_mask_product = lambda: steps.append("write cosmic-ray masks")

    collection = recipe.prepare_frames()

    assert processedPaths == sourcePaths
    # THE MASKS ARE WRITTEN ONCE, AFTER EVERY FRAME HAS BEEN CLEANED
    assert steps == ["prepare", "prepare", "write cosmic-ray masks"]
    assert list(collection.summary[recipe.kw("MJDOBS")]) == [60_000.0, 60_001.0]
    assert list(collection.summary["filename"]) == ["earlier.fits", "later.fits"]


def test_a_second_prepare_frames_call_does_not_duplicate_the_cosmic_ray_masks(
    tmp_path: Path,
    log: object,
) -> None:
    recipe = _prepare_frames_recipe(tmp_path, log)
    recipe.sofName = "synthetic"
    recipe.qcDir = str(tmp_path)
    recipe.cosmicRayMasks = []
    recipe.cosmicRayProduct = None
    recipe.inputFrames = SimpleNamespace(files_filtered=lambda include_path: ["raw.fits"])
    preparedPath = str(prepared_fits(tmp_path / "prepared.fits", seed=1))

    def prepare(frame: str, save: bool) -> str:
        recipe.cosmicRayMasks.append(
            {"fileName": frame, "mjdObs": 60_000.0, "dateObs": None, "mask": np.zeros((4, 4), dtype=np.uint8)}
        )
        return preparedPath

    recipe._prepare_single_frame = prepare

    recipe.prepare_frames()
    recipe.prepare_frames()

    assert len(recipe.cosmicRayMasks) == 1
    with fits.open(tmp_path / "synthetic_LACOSMIC_MASK.fits") as hdus:
        assert len(hdus) == 2


def test_write_round_trip_preserves_prepared_extensions(
    tmp_path: Path,
    log: object,
) -> None:
    recipe = _recipe(tmp_path, log)
    frame = synthetic_ccd(prepared=True)

    outputPath = recipe._write(
        frame=frame,
        filedir=str(tmp_path),
        filename="prepared.fits",
        product=False,
    )

    with fits.open(outputPath) as hdus:
        assert [hdu.name for hdu in hdus] == ["FLUX", "QUAL", "ERRS"]
    restored = CCDData.read(
        outputPath,
        hdu="FLUX",
        unit=u.electron,
        hdu_uncertainty="ERRS",
        hdu_mask="QUAL",
        key_uncertainty_type="UTYPE",
    )
    assert restored.shape == (32, 32)
    assert restored.unit == u.electron
    assert restored.header["ESO SEQ ARM"] == "VIS"
    assert restored.mask[0, 0]
    np.testing.assert_allclose(restored.data, frame.data)
    assert np.allclose(restored.uncertainty.array, 1.5)


def test_a_write_that_dies_mid_file_leaves_no_product_at_the_final_path(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1697: a killed write must not leave a truncated product for the next run to skip."""
    # ARRANGE
    recipe = _recipe(tmp_path, log)
    productDir = tmp_path / "reduced" / "2024-01-02" / "soxs-mbias"

    def cut_short(self: fits.HDUList, name: str, *args: object, **kwargs: object) -> None:
        Path(name).write_bytes(b"SIMPLE  =")
        raise OSError("disk full")

    monkeypatch.setattr(fits.HDUList, "writeto", cut_short)

    # ACT
    with pytest.raises(OSError, match="disk full"):
        recipe._write(frame=synthetic_ccd(prepared=True), filedir=str(tmp_path), filename="product.fits")

    # ASSERT
    assert list(productDir.iterdir()) == []


def test_a_product_write_replaces_an_earlier_product_whole(tmp_path: Path, log: object) -> None:
    # ARRANGE
    recipe = _recipe(tmp_path, log)
    productPath = tmp_path / "reduced" / "2024-01-02" / "soxs-mbias" / "product.fits"
    productPath.parent.mkdir(parents=True)
    productPath.write_bytes(b"truncated leftover")

    # ACT
    recipe._write(frame=synthetic_ccd(prepared=True), filedir=str(tmp_path), filename="product.fits")

    # ASSERT
    with fits.open(productPath, checksum=True) as hdus:
        assert [hdu.name for hdu in hdus] == ["FLUX", "QUAL", "ERRS"]
    assert [path.name for path in productPath.parent.iterdir()] == ["product.fits"]


def _preparing_recipe(tmp_path: Path, log: object) -> base_recipe:
    recipe = _recipe(tmp_path, log)
    calibrationPath = tmp_path / "calibrations"
    calibrationPath.mkdir()
    badPixelData = np.zeros((32, 32), dtype=np.uint8)
    badPixelData[1, 2] = 1
    fits.PrimaryHDU(badPixelData).writeto(calibrationPath / "bitmap.fits")
    recipe.calibrationRootPath = str(calibrationPath)
    recipe.detectorParams = {
        "gain": np.float32(2.0),
        "ron": np.float32(3.0),
        "bad-pixel map": {"1x1": "bitmap.fits"},
    }
    recipe.arm = "VIS"
    recipe.recipeSettings = {"use_lacosmic": False}
    recipe.debug = False
    recipe.xsh2soxs = lambda frame: frame
    recipe._trim_frame = lambda frame: frame
    return recipe


def test_prepare_single_frame_uses_shape_matched_bad_pixel_map(
    tmp_path: Path,
    log: object,
) -> None:
    recipe = _preparing_recipe(tmp_path, log)
    inputPath = raw_fits(tmp_path / "raw.fits")

    preparedPath = recipe._prepare_single_frame(str(inputPath))
    prepared = CCDData.read(
        preparedPath,
        hdu="FLUX",
        unit=u.electron,
        hdu_uncertainty="ERRS",
        hdu_mask="QUAL",
        key_uncertainty_type="UTYPE",
    )

    assert preparedPath == str(tmp_path / "prepared" / "raw_pre.fits")
    assert prepared.shape == (32, 32)
    assert prepared.unit == u.electron
    assert prepared.mask[1, 2]
    assert "SXSPRE" in prepared.header
    # THE PRE TAG TIMESTAMP CARRIES A FRACTIONAL-SECOND COMPONENT, UNLIKE
    # EVERY QC ROW TIMESTAMP IN THIS MODULE, AND NO UTC OFFSET MARKER.
    assert re.match(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{6}$", prepared.header["SXSPRE"])
    assert np.issubdtype(prepared.uncertainty.array.dtype, np.floating)
    assert prepared.uncertainty.array.dtype.itemsize == np.dtype(np.float32).itemsize
    np.testing.assert_allclose(prepared.uncertainty.array, 3.0)
    np.testing.assert_allclose(prepared.data, fits.getdata(inputPath) * 2.0)


def test_prepare_single_frame_reads_a_compressed_frame_and_names_the_output_without_z(
    tmp_path: Path,
    log: object,
) -> None:
    recipe = _preparing_recipe(tmp_path, log)
    sourcePath = raw_fits(tmp_path / "source.fits")
    inputPath = lzw_compressed_fits(sourcePath, tmp_path / "raw.fits.Z")
    compressedBytes = inputPath.read_bytes()

    preparedPath = recipe._prepare_single_frame(str(inputPath))

    assert preparedPath == str(tmp_path / "prepared" / "raw_pre.fits")
    np.testing.assert_allclose(fits.getdata(preparedPath, extname="FLUX"), fits.getdata(sourcePath) * 2.0)
    assert inputPath.read_bytes() == compressedBytes
    assert not (tmp_path / "raw.fits").exists()
    assert [p.name for p in tmp_path.rglob("*.Z")] == ["raw.fits.Z"]


def test_prepare_single_frame_leaves_existing_prepared_layout_unchanged(
    tmp_path: Path,
    log: object,
) -> None:
    """Prepared FITS input remains a stable path instead of being prepared twice."""
    recipe = _recipe(tmp_path, log)
    recipe.detectorParams = {}
    inputPath = prepared_fits(tmp_path / "already-prepared.fits", seed=7)

    result = recipe._prepare_single_frame(str(inputPath))

    assert result == str(inputPath)
    with fits.open(inputPath) as hdus:
        assert [hdu.name for hdu in hdus] == ["FLUX", "QUAL", "ERRS"]
