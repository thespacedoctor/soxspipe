"""L.A.Cosmic sees a sky-line background, so it stops flagging the edges of flat-topped sky lines (DY-2716).

Through a wide NIR slit a bright OH line is a plateau a few pixels wide with near-vertical edges. L.A.Cosmic flags
the corners and edges of the plateau as cosmic rays (DY-2617). A running median along the slit (detector y) keeps
the sky lines, which are smooth along the slit, and drops the cosmic rays, which are not. Passed to L.A.Cosmic as its
background (`inbkg`), it removes the sky lines from the detection only.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from astropy import units as u
from astropy.nddata import CCDData
from scipy import ndimage

from tests.factories.prepared_frames import prepare_frame_recipe

pytestmark = pytest.mark.unit

FRAME_SIZE = 96
SKY_LEVEL = 200.0
READ_NOISE = 6.5
# TWO FLAT-TOPPED SKY LINES, 6 PIX WIDE, TILTED BY 0.18 PIX IN X PER ROW: THE SHAPE OF A BRIGHT OH LINE THROUGH THE
# 1.5 ARCSEC NIR SLIT (DY-2617)
LINE_STARTS = (30.0, 60.0)
LINE_AMPLITUDES = (15000.0, 8000.0)
LINE_WIDTH = 6.0
LINE_TILT = 0.18
RAY_LEVEL = 5000.0
RAYS = ((10, 10), (80, 15), (50, 50), (20, 85), (70, 88))
TRACK_ROW = 40
TRACK_COLUMNS = slice(10, 13)
SKY_LINE_MEDIAN = 5
NIR_SETTINGS = {"lacosmic-sigma": 25, "lacosmic-grow-pixels": 0}


def _line(amplitude: float, start: float) -> np.ndarray:
    """Return a flat-topped tilted line: each pixel holds the fraction of its width inside the line."""
    columns = np.arange(FRAME_SIZE)[None, :]
    left = start + LINE_TILT * np.arange(FRAME_SIZE)[:, None]
    inside = np.minimum(columns + 1, left + LINE_WIDTH) - np.maximum(columns, left)
    return amplitude * np.clip(inside, 0, 1)


def _sky_line_frame(seed: int) -> CCDData:
    """Return a frame in electrons with Poisson-like noise, two flat-topped sky lines and cosmic rays off the lines."""
    sky = SKY_LEVEL + sum(
        _line(amplitude, start) for amplitude, start in zip(LINE_AMPLITUDES, LINE_STARTS, strict=True)
    )
    data = np.random.default_rng(seed).normal(sky, np.sqrt(sky + READ_NOISE**2)).astype(np.float32)
    for ray in RAYS:
        data[ray] += RAY_LEVEL
    data[TRACK_ROW, TRACK_COLUMNS] += RAY_LEVEL
    return CCDData(data, unit=u.electron, mask=np.zeros(data.shape, dtype=bool))


def _sky_line_zone() -> np.ndarray:
    """Return the sky-line pixels and their neighbours."""
    lines = sum(_line(1.0, start) for start in LINE_STARTS) > 0
    return ndimage.binary_dilation(lines)


def _nir_recipe(log: Any, tmpPath: Path, armSettings: dict[str, Any]) -> Any:
    recipe = prepare_frame_recipe(
        log,
        tmpPath,
        arm="NIR",
        recipeName="soxs-stare",
        recipeSettings={"use_lacosmic": True, "nir": armSettings},
    )
    recipe.kw = lambda name: name
    return recipe


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_sky_line_edges_are_not_flagged_but_cosmic_rays_are_when_the_sky_line_median_is_set(
    log: Any, tmp_path: Path, seed: int
) -> None:
    # ARRANGE
    recipe = _nir_recipe(log, tmp_path, {**NIR_SETTINGS, "lacosmic-sky-line-median": SKY_LINE_MEDIAN})
    frame = _sky_line_frame(seed)

    # ACT
    cleaned = recipe._clean_cosmic_rays(frame, str(tmp_path / "raw.fits"))

    # ASSERT
    mask = np.asarray(cleaned.mask, dtype=bool)
    assert not (mask & _sky_line_zone()).any()
    assert all(mask[ray] for ray in RAYS)
    assert mask[TRACK_ROW, TRACK_COLUMNS].all()


@pytest.mark.parametrize("armSettings", [{"lacosmic-sky-line-median": None}, {}], ids=["null", "key-missing"])
def test_sky_line_edges_are_flagged_when_the_sky_line_median_is_off(
    log: Any, tmp_path: Path, armSettings: dict[str, Any]
) -> None:
    """Without the background the synthetic lines trigger L.A.Cosmic, so the test above is not vacuous."""
    # ARRANGE
    recipe = _nir_recipe(log, tmp_path, {**NIR_SETTINGS, **armSettings})
    frame = _sky_line_frame(0)

    # ACT
    cleaned = recipe._clean_cosmic_rays(frame, str(tmp_path / "raw.fits"))

    # ASSERT
    mask = np.asarray(cleaned.mask, dtype=bool)
    assert (mask & _sky_line_zone()).sum() > 100
    assert all(mask[ray] for ray in RAYS)


@pytest.mark.parametrize(
    ("armSettings", "expectsBackground"),
    [
        pytest.param({"lacosmic-sky-line-median": SKY_LINE_MEDIAN}, True, id="set"),
        pytest.param({"lacosmic-sky-line-median": None}, False, id="null"),
        pytest.param({}, False, id="key-missing"),
    ],
)
def test_lacosmic_gets_a_background_only_when_the_sky_line_median_is_set(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    armSettings: dict[str, Any],
    expectsBackground: bool,
) -> None:
    # ARRANGE
    import ccdproc

    recipe = _nir_recipe(log, tmp_path, {**NIR_SETTINGS, **armSettings})
    frame = _sky_line_frame(0)
    calls: list[dict[str, Any]] = []

    def spying_lacosmic(ccd: CCDData, **kwargs: Any) -> CCDData:
        calls.append(kwargs)
        return ccd

    monkeypatch.setattr(ccdproc, "cosmicray_lacosmic", spying_lacosmic)

    # ACT
    recipe._clean_cosmic_rays(frame, str(tmp_path / "raw.fits"))

    # ASSERT
    assert len(calls) == 1
    if expectsBackground:
        expected = ndimage.median_filter(frame.data, size=(SKY_LINE_MEDIAN, 1), mode="nearest")
        assert np.array_equal(calls[0]["inbkg"], expected)
    else:
        assert calls[0].get("inbkg") is None


def test_the_sky_line_background_is_a_running_median_along_the_slit() -> None:
    """A structure that is smooth along y stays; a one-pixel spike goes."""
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import sky_line_background

    data = np.tile(np.arange(8, dtype=np.float32), (8, 1))
    data[4, 3] = 1000.0

    # ACT
    background = sky_line_background(data, 5)

    # ASSERT
    assert background.dtype == np.float32
    assert background.flags["C_CONTIGUOUS"]
    assert np.array_equal(background, np.tile(np.arange(8, dtype=np.float32), (8, 1)))


def test_no_sky_line_background_is_made_when_the_setting_is_null() -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import sky_line_background

    # ACT / ASSERT
    assert sky_line_background(np.ones((4, 4)), None) is None


@pytest.mark.parametrize(
    ("instrument", "expectedByArm"),
    [
        pytest.param("soxs", {"vis": None, "nir": SKY_LINE_MEDIAN}, id="soxs-nir-only"),
        pytest.param("xsh", {"uvb": None, "vis": None, "nir": None}, id="xsh-off"),
    ],
)
def test_the_shipped_settings_set_the_sky_line_median_for_soxs_nir_only(
    instrument: str, expectedByArm: dict[str, Any]
) -> None:
    """The fix was measured on SOXS NIR only (DY-2617); every other arm keeps its output."""
    # ARRANGE
    import yaml

    import soxspipe

    settingsPath = Path(soxspipe.__file__).parent / f"{instrument}_default_settings.yaml"

    # ACT
    settings = yaml.safe_load(settingsPath.read_text())

    # ASSERT
    lacosmicRecipes = [
        name for name, block in settings.items() if isinstance(block, dict) and block.get("use_lacosmic")
    ]
    assert lacosmicRecipes
    for name in lacosmicRecipes:
        for arm, expected in expectedByArm.items():
            assert settings[name][arm]["lacosmic-sky-line-median"] == expected, (name, arm)


@pytest.mark.parametrize("medianPixels", [0, 1, -3, 2.5, True, "5"])
def test_a_sky_line_median_that_is_not_a_whole_number_of_two_or_more_is_refused(medianPixels: Any) -> None:
    # ARRANGE
    from soxspipe.commonutils.cosmic_ray_mask import sky_line_background

    # ACT / ASSERT
    with pytest.raises(ValueError, match="lacosmic-sky-line-median"):
        sky_line_background(np.ones((4, 4)), medianPixels)


def _lacosmic_recipes() -> list[str]:
    """Return the SOXS recipe blocks that run L.A.Cosmic, from the shipped settings."""
    from tests.factories.shipped_settings import shipped_settings

    settings = shipped_settings("soxs_default_settings.yaml")
    return [name for name, block in settings.items() if isinstance(block, dict) and block.get("use_lacosmic")]


# WITH THE SKY-LINE BACKGROUND, NIR HITS ARE GROWN LIKE VIS HITS (DY-2716)
LACOSMIC_RECIPES = _lacosmic_recipes()


@pytest.mark.parametrize("recipeName", LACOSMIC_RECIPES)
def test_the_soxs_registry_supersedes_the_nir_growth_of_zero_with_one(recipeName: str) -> None:
    # ARRANGE
    from soxspipe.commonutils.settings_migration import superseded_defaults

    path = f"{recipeName}/nir/lacosmic-grow-pixels"

    # ACT
    chain = [(item.old, item.new, item.ticket) for item in superseded_defaults("soxs") if item.path == path]

    # ASSERT
    assert chain == [(0, 1, "DY-2716")]


def test_a_session_from_before_dy2716_gets_the_sky_line_background_and_nir_growth_and_keeps_vis() -> None:
    # ARRANGE
    import copy

    from soxspipe.commonutils.settings_migration import apply_migration, superseded_defaults
    from tests.factories.shipped_settings import shipped_settings

    defaults = shipped_settings("soxs_default_settings.yaml")
    session = copy.deepcopy(defaults)
    for name in LACOSMIC_RECIPES:
        session[name]["nir"]["lacosmic-grow-pixels"] = 0
        for arm in ("vis", "nir"):
            del session[name][arm]["lacosmic-sky-line-median"]

    # ACT
    migrated = apply_migration(session, defaults, superseded_defaults("soxs")).settings

    # ASSERT
    for name in LACOSMIC_RECIPES:
        assert migrated[name]["nir"]["lacosmic-grow-pixels"] == 1, name
        assert migrated[name]["nir"]["lacosmic-sky-line-median"] == SKY_LINE_MEDIAN, name
        assert migrated[name]["vis"]["lacosmic-grow-pixels"] == 1, name
        assert migrated[name]["vis"]["lacosmic-sky-line-median"] is None, name
