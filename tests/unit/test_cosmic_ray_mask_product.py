"""Contracts for the cosmic-ray mask QC product (DY-1721).

Frame preparation runs L.A.Cosmic on each raw frame. The pixels it newly flags are collected on the recipe and
written once, as one multi-extension FITS file with one image extension per cleaned raw frame, together with a
QC row holding the total number of flagged pixels.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData

from soxspipe.recipes import base_recipe
from tests.factories.prepared_frames import KEYWORDS, QC_COLUMNS
from tests.factories.prepared_frames import prepare_frame_recipe as _stub_recipe

pytestmark = pytest.mark.unit

FRAME_SIZE = 64
SKY_LEVEL = 100.0
NOISE_LEVEL = 3.0
SPIKE_LEVEL = 60000.0
BAD_PIXEL = (10, 10)
FIRST_RAY = (30, 40)
SECOND_RAY = (50, 20)
# A ONE-PIXEL HIT IS GROWN BY ONE PIXEL IN EVERY DIRECTION, SO IT MASKS A 3X3 SQUARE (DY-2601)
GROWN_HIT_PIXELS = 9
MASK_PRODUCT_LABEL = "LACOSMIC_MASK"
MASK_QC_NAME = "COSMIC RAY PIX NUM"
PRODUCT_COLUMNS = [
    "soxspipe_recipe",
    "product_label",
    "file_name",
    "file_type",
    "obs_date_utc",
    "reduction_date_utc",
    "file_path",
    "label",
]
LACOSMIC_SETTINGS = {"use_lacosmic": True, "vis": {"lacosmic-sigma": 25, "lacosmic-grow-pixels": 1}}


def _raw_object_frame(
    tmpPath: Path,
    name: str,
    rays: tuple[tuple[int, int], ...],
    mjdObs: float | str,
    seed: int,
) -> str:
    """Write a noisy 64x64 raw frame with a spike on the bad pixel and on each ray position."""
    data = np.random.default_rng(seed).normal(SKY_LEVEL, NOISE_LEVEL, (FRAME_SIZE, FRAME_SIZE)).astype(np.float32)
    data[BAD_PIXEL] = SPIKE_LEVEL
    for ray in rays:
        data[ray] = SPIKE_LEVEL
    frame = CCDData(data, unit=u.adu)
    frame.header[KEYWORDS["DPR_TYPE"]] = "OBJECT"
    frame.header[KEYWORDS["OBS_NAME"]] = "synthetic"
    frame.header[KEYWORDS["CP_TEMP_C"]] = -40.0
    frame.header[KEYWORDS["NIR_TEMP_K"]] = 80.0
    frame.header[KEYWORDS["VIS_TEMP_C"]] = -110.0
    frame.header["MJD-OBS"] = mjdObs
    frame.header["DATE-OBS"] = "2024-01-02T03:04:05.000"
    path = tmpPath / name
    frame.write(str(path), overwrite=True)
    return str(path)


def _bad_pixel_map(calibrationPath: Path) -> None:
    """Write a 64x64 bad-pixel map with one bad pixel."""
    calibrationPath.mkdir(parents=True, exist_ok=True)
    mask = np.zeros((FRAME_SIZE, FRAME_SIZE), dtype=np.int16)
    mask[BAD_PIXEL] = 1
    CCDData(mask, unit=u.dimensionless_unscaled).write(str(calibrationPath / "bpm.fits"), overwrite=True)


def _recipe(log: Any, tmpPath: Path, recipeSettings: dict[str, Any] | None = None) -> base_recipe:
    """Build a stub recipe that can prepare frames, collect cosmic-ray masks and register QC products."""
    _bad_pixel_map(tmpPath / "calibrations")
    recipe = _stub_recipe(
        log,
        tmpPath,
        recipeName="soxs-stare",
        recipeSettings=LACOSMIC_SETTINGS if recipeSettings is None else recipeSettings,
    )
    recipe.detectorParams["science-pixels"] = {
        "rows": {"start": 0, "end": FRAME_SIZE},
        "columns": {"start": 0, "end": FRAME_SIZE},
    }
    keywords = {**KEYWORDS, "MJDOBS": "MJD-OBS", "DATE_OBS": "DATE-OBS"}
    recipe.kw = lambda name: keywords.get(name, name)
    recipe.sofName = "OBJECT_VIS"
    recipe.qcDir = str(tmpPath / "qc")
    Path(recipe.qcDir).mkdir()
    recipe.dateObs = None
    recipe.cosmicRayMasks = []
    recipe.products = pd.DataFrame({column: [] for column in PRODUCT_COLUMNS})
    recipe.qc = pd.DataFrame({column: [] for column in QC_COLUMNS})
    return recipe


def _report(recipe: base_recipe) -> pd.DataFrame:
    """Run the real `report_output` on the stub recipe."""
    recipe.verbose = False
    recipe.conn = None
    recipe.inst = "xsh"
    recipe.dateObs = "2024-01-02T03:04:05.000"
    return recipe.report_output()


def _mask_path(recipe: base_recipe) -> Path:
    return Path(recipe.qcDir) / f"{recipe.sofName}_LACOSMIC_MASK.fits"


def test_a_cosmic_ray_is_written_to_the_qc_mask_and_the_bad_pixel_is_not(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawPath = _raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), mjdObs=60000.5, seed=1)
    recipe._prepare_single_frame(rawPath)

    # ACT
    recipe._write_cosmic_ray_mask_product()

    # ASSERT
    with fits.open(_mask_path(recipe)) as hdus:
        assert len(hdus) == 2
        mask = hdus[1].data
        assert mask.dtype == np.uint8
        assert mask[FIRST_RAY] == 1
        assert mask[BAD_PIXEL] == 0
        assert mask.sum() == GROWN_HIT_PIXELS
        assert mask[FIRST_RAY[0] - 1 : FIRST_RAY[0] + 2, FIRST_RAY[1] - 1 : FIRST_RAY[1] + 2].all()
        header = hdus[1].header
        assert header["ORIGFILE"] == "raw_1.fits"
        assert header["MJD-OBS"] == pytest.approx(60000.5)
        assert header["DATE-OBS"] == "2024-01-02T03:04:05.000"
        assert header["NCRPIX"] == GROWN_HIT_PIXELS


def test_the_mask_product_and_its_qc_value_are_registered_when_the_recipe_reports(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), 60000.5, seed=1))
    recipe._write_cosmic_ray_mask_product()

    # ACT
    qcTable = _report(recipe)

    # ASSERT
    assert len(recipe.products) == 1
    product = recipe.products.iloc[0]
    assert product["product_label"] == MASK_PRODUCT_LABEL
    assert product["label"] == "QC"
    assert product["file_name"] == "OBJECT_VIS_LACOSMIC_MASK.fits"
    assert product["obs_date_utc"] == "2024-01-02T03:04:05.000"
    assert qcTable["qc_name"].tolist() == [MASK_QC_NAME]
    assert qcTable["qc_value"].tolist() == [GROWN_HIT_PIXELS]
    assert qcTable["sof_name"].tolist() == ["OBJECT_VIS.sof"]


def test_the_rows_are_registered_once_and_under_the_real_sof_name_when_each_frame_is_reported_on_its_own(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), 60000.5, seed=1))
    recipe._write_cosmic_ray_mask_product()
    recipe.add_qc(
        qcName="OTHER", qcValue=1, qcComment="another QC", reductionDateUtc="2024-01-02T00:00:00", toHeader=False
    )
    recipe.sofName = "OBJECT_VIS_F1"

    # ACT
    firstPass = _report(recipe)
    recipe.qc = pd.DataFrame({column: [] for column in QC_COLUMNS})
    recipe.products = pd.DataFrame({column: [] for column in PRODUCT_COLUMNS})
    recipe.add_qc(
        qcName="OTHER", qcValue=2, qcComment="another QC", reductionDateUtc="2024-01-02T00:00:00", toHeader=False
    )
    recipe.sofName = "OBJECT_VIS_F2"
    secondPass = _report(recipe)

    # ASSERT
    assert firstPass.set_index("qc_name")["sof_name"].to_dict() == {
        MASK_QC_NAME: "OBJECT_VIS.sof",
        "OTHER": "OBJECT_VIS_F1.sof",
    }
    assert secondPass["qc_name"].tolist() == ["OTHER"]
    assert recipe.products.empty


def test_a_multi_frame_sof_gives_one_file_with_one_extension_per_frame_in_order(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), 60000.5, seed=1))
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_2.fits", (SECOND_RAY,), 60000.6, seed=2))

    # ACT
    recipe._write_cosmic_ray_mask_product()

    # ASSERT
    assert [path.name for path in Path(recipe.qcDir).iterdir()] == ["OBJECT_VIS_LACOSMIC_MASK.fits"]
    with fits.open(_mask_path(recipe)) as hdus:
        assert len(hdus) == 3
        assert [hdu.header["ORIGFILE"] for hdu in hdus[1:]] == ["raw_1.fits", "raw_2.fits"]
        assert hdus[1].data[FIRST_RAY] == 1
        assert hdus[1].data[SECOND_RAY] == 0
        assert hdus[2].data[SECOND_RAY] == 1
        assert hdus[2].data[FIRST_RAY] == 0
    assert _report(recipe)["qc_value"].tolist() == [2 * GROWN_HIT_PIXELS]


def test_a_raw_file_name_longer_than_one_card_gets_the_longstrn_card_in_its_extension(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    longName = "raw_" + "long_raw_frame_name_" * 4 + ".fits"
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, longName, (FIRST_RAY,), 60000.5, seed=1))

    # ACT
    recipe._write_cosmic_ray_mask_product()

    # ASSERT
    with fits.open(_mask_path(recipe)) as hdus:
        assert hdus[1].header["ORIGFILE"] == longName
        assert hdus[1].header["LONGSTRN"] == "OGIP 1.0"


def test_no_file_and_no_qc_value_are_written_when_lacosmic_is_off(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path, recipeSettings={"use_lacosmic": False, "vis": {"lacosmic-sigma": 25}})
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), 60000.5, seed=1))

    # ACT
    recipe._write_cosmic_ray_mask_product()
    qcTable = _report(recipe)

    # ASSERT
    assert list(Path(recipe.qcDir).iterdir()) == []
    assert recipe.products.empty
    assert qcTable.empty


def test_a_frame_with_no_cosmic_rays_still_gets_an_empty_extension_and_a_zero_count(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_1.fits", (), 60000.5, seed=1))

    # ACT
    recipe._write_cosmic_ray_mask_product()
    qcTable = _report(recipe)

    # ASSERT
    with fits.open(_mask_path(recipe)) as hdus:
        assert hdus[1].data.sum() == 0
        assert hdus[1].header["NCRPIX"] == 0
    assert qcTable["qc_value"].tolist() == [0]


def test_extensions_follow_observation_time_whatever_the_order_the_frames_were_prepared_in(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_late.fits", (SECOND_RAY,), 60000.9, seed=2))
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_early.fits", (FIRST_RAY,), 60000.1, seed=1))

    # ACT
    recipe._write_cosmic_ray_mask_product()

    # ASSERT
    with fits.open(_mask_path(recipe)) as hdus:
        assert [hdu.header["ORIGFILE"] for hdu in hdus[1:]] == ["raw_early.fits", "raw_late.fits"]


def test_an_extension_omits_the_observation_time_cards_when_the_frame_has_none() -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import cosmic_ray_mask_hdulist

    mask = np.zeros((4, 4), dtype=np.uint8)
    mask[1, 2] = 1

    # ACT
    hdus = cosmic_ray_mask_hdulist([{"fileName": "raw.fits", "mjdObs": None, "dateObs": None, "mask": mask}])

    # ASSERT
    header = hdus[1].header
    assert hdus[1].name == "CRMASK"
    assert "MJD-OBS" not in header
    assert "DATE-OBS" not in header
    assert header["NCRPIX"] == 1


def test_each_crmask_extension_has_its_own_extver_so_no_two_hdus_share_name_and_version() -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import cosmic_ray_mask_hdulist

    entries = [
        {"fileName": f"raw_{index}.fits", "mjdObs": None, "dateObs": None, "mask": np.zeros((2, 2), dtype=np.uint8)}
        for index in range(3)
    ]

    # ACT
    hdus = cosmic_ray_mask_hdulist(entries)

    # ASSERT
    assert [(hdu.name, hdu.ver) for hdu in hdus[1:]] == [("CRMASK", 1), ("CRMASK", 2), ("CRMASK", 3)]
    assert hdus["CRMASK", 2].header["ORIGFILE"] == "raw_1.fits"


def test_only_the_pixels_cleaning_newly_flagged_are_in_the_new_mask() -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import new_cosmic_ray_mask

    before = np.array([[True, False], [False, False]])
    after = np.array([[True, True], [False, False]])

    # ACT
    newMask = new_cosmic_ray_mask(before, after)

    # ASSERT
    assert newMask.dtype == np.uint8
    assert newMask.tolist() == [[0, 1], [0, 0]]


def test_a_non_numeric_mjd_obs_sorts_after_the_numeric_ones_instead_of_raising(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_a_bad.fits", (FIRST_RAY,), "not a number", seed=1))
    recipe._prepare_single_frame(_raw_object_frame(tmp_path, "raw_z_good.fits", (SECOND_RAY,), 60000.9, seed=2))

    # ACT
    recipe._write_cosmic_ray_mask_product()

    # ASSERT
    with fits.open(_mask_path(recipe)) as hdus:
        assert [hdu.header["ORIGFILE"] for hdu in hdus[1:]] == ["raw_z_good.fits", "raw_a_bad.fits"]
        assert "MJD-OBS" not in hdus[2].header


def test_a_path_object_keeps_its_file_name(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawPath = Path(_raw_object_frame(tmp_path, "raw_1.fits", (FIRST_RAY,), 60000.5, seed=1))
    frame = CCDData.read(str(rawPath), unit=u.adu)
    frame.mask = np.zeros(frame.data.shape, dtype=bool)
    frame.uncertainty = None

    # ACT
    entry = recipe._cosmic_ray_entry(frame, frame.mask.copy(), rawPath)

    # ASSERT
    assert entry["fileName"] == "raw_1.fits"


@pytest.mark.parametrize("growPixels", [-1, 1.5, True, "1"])
def test_a_growth_that_is_not_a_whole_number_of_zero_or_more_is_refused(growPixels: Any) -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import grow_cosmic_ray_hits

    maskAfter = np.zeros((4, 4), dtype=bool)
    maskAfter[1, 1] = True

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="lacosmic-grow-pixels"):
        grow_cosmic_ray_hits(np.zeros((4, 4), dtype=bool), maskAfter, growPixels)


def test_the_shipped_soxs_settings_grow_vis_hits_by_one_pixel_and_leave_nir_hits_alone() -> None:
    """NIR L.A.Cosmic hits fall on bright OH line cores, so growing them would shift the sky model (DY-2601)."""
    # ARRANGE
    import yaml

    import soxspipe

    settingsPath = Path(soxspipe.__file__).parent / "soxs_default_settings.yaml"

    # ACT
    settings = yaml.safe_load(settingsPath.read_text())

    # ASSERT
    lacosmicRecipes = [
        name for name, block in settings.items() if isinstance(block, dict) and block.get("use_lacosmic")
    ]
    assert sorted(lacosmicRecipes) == sorted(
        ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset", "soxs-offset-std"]
    )
    for name in lacosmicRecipes:
        assert settings[name]["vis"]["lacosmic-grow-pixels"] == 1, name
        assert settings[name]["nir"]["lacosmic-grow-pixels"] == 0, name
