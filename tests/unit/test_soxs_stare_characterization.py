"""Characterization of `soxs_stare.__init__` and `soxs_stare.verify_input_frames`.

These tests pin what the recipe does today, before its constructor is split.
They are the recipe-layer constructor seam the tier 3 spec asks for: the
orchestration tests build a recipe with `__new__`, and the public-contract
test replaces `base_recipe.__init__` wholesale, so the stare constructor has
never run against the real inherited constructor in the suite.

The constructor tests call the real `soxs_stare.__init__`. Everything the
recipe inherits is replaced at its own boundary — the session lookup, the
product-path prediction, the recipe logger, the basic frame verification and
the frame preparation — so what runs for real is the recipe's own constructor
and its own `verify_input_frames`.

Stare differs from the first two tier-3 recipes in three ways the tests pin:
it builds `set_of_files` with no `ext` argument, it reads its recipe settings
before collecting the frames, and it names its products from the set-of-files
name after the frames are prepared. Without a set-of-files name, that last
step calls a name the module never imports (DY-111). Since DY-90 every route
into the constructor sets a name, so the branch is no longer reached through it.

`verify_input_frames` is tested by direct call. Its NIR branch and its
error-reporting block are the lines the suite does not reach, and every
rejection message is pinned exactly.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
from astropy.nddata import CCDData
from astropy.time import Time

import soxspipe.commonutils as commonutils
import soxspipe.commonutils.set_of_files as set_of_files_module
import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils import keyword_lookup
from soxspipe.recipes.base_recipe import base_recipe
from soxspipe.recipes.soxs_stare import soxs_stare
from tests.factories import raw_fits, synthetic_ccd
from tests.factories.stacks import counted

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def stubbed_ascii_spectrum(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep the ASCII writer off the synthetic extraction paths, which name no FITS file on disk."""
    import soxspipe.commonutils.spectrum_ascii as spectrum_ascii

    monkeypatch.setattr(
        spectrum_ascii, "write_ascii_spectrum_product", lambda spectrumPath, isFluxCalibrated, products, *_: products
    )


# THE STARE RECIPE SETTINGS THE CONSTRUCTOR READS BEFORE IT COLLECTS FRAMES.
STARE_SETTINGS = {"sky-subtraction": {"subtract_sky": True}, "use_flat": True}

# THE CALIBRATIONS A UVB OR VIS SET OF FRAMES MUST CARRY TO PASS VERIFICATION.
UVB_VIS_CATEGORIES = ["MASTER_BIAS_VIS", "DISP_TAB_VIS"]


def _uvb_vis_message(arm: str, missing: str) -> str:
    """Return the rejection message the UVB/VIS branch renders for one frame."""
    return (
        f"Input frames for soxspipe stare need to be an object frame (OBJECT_{arm}), "
        f"a dispersion map image (DISP_IMAGE_{arm}), a dispersion map table (DISP_TAB_{arm}), "
        f"an order-location table (ORDER_TAB_{arm}), a master-bias (MASTER_BIAS_{arm}), "
        f"a master-flat (MASTER_FLAT_{arm}) and optionally a master dark (MASTER_DARK_{arm}) "
        f"for UVB/VIS. The sof file is missing a {missing} frame."
    )


# THE PART OF EVERY NIR REJECTION MESSAGE THAT NAMES THE EXPECTED INPUT.
NIR_EXPECTED_INPUT = (
    "Input frames for soxspipe stare need to be an object frame (OBJECT_NIR), "
    "a dispersion map image (DISP_IMAGE_NIR), a dispersion map table (DISP_TAB_NIR), "
    "an order-location table (ORDER_TAB_NIR), a master-flat (MASTER_FLAT_NIR) "
    "and master dark (MASTER_DARK_NIR) or off-frame for NIR."
)


class FrameInventory:
    """Inventory exposing the `ImageFileCollection` seams the recipe uses."""

    def __init__(self, *, calls: list[str] | None = None) -> None:
        self.calls = calls
        self.sortedBy: list[str] | None = None
        self.summary = "SUMMARY TABLE"

    def sort(self, keywords: list[str]) -> None:
        self.sortedBy = list(keywords)
        if self.calls is not None:
            self.calls.append("sort")


def _stub_basics(
    monkeypatch: pytest.MonkeyPatch,
    calls: list[str] | None = None,
    *,
    imageTypes: list[str] | None = None,
    imageTechniques: list[str] | None = None,
    imageCategories: list[str] | None = None,
    arm: str = "VIS",
) -> None:
    """Replace the inherited basic verification with the classifications it returns.

    The real basic verification is what records ``self.arm``, so the stub
    records it too. Stare's own verification branches on that attribute
    immediately afterwards.
    """
    resolvedTypes = ["OBJECT"] if imageTypes is None else imageTypes
    resolvedTechniques = ["ECHELLE,SLIT,STARE"] if imageTechniques is None else imageTechniques
    resolvedCategories = UVB_VIS_CATEGORIES if imageCategories is None else imageCategories

    def fake_basics(self: soxs_stare) -> tuple[list[str], list[str], list[str]]:
        if calls is not None:
            calls.append("verify")
        self.arm = arm
        return list(resolvedTypes), list(resolvedTechniques), list(resolvedCategories)

    monkeypatch.setattr(base_recipe, "_verify_input_frames_basics", fake_basics)


def _unconstructed_recipe(log: Any, *, settings: dict[str, Any] | None = None) -> soxs_stare:
    """Return an unconstructed recipe carrying only what verification reads."""
    recipe = soxs_stare.__new__(soxs_stare)
    recipe.log = log
    recipe.arm = None
    recipe.settings = {} if settings is None else settings
    recipe.inputFrames = FrameInventory()
    recipe.kw = lambda keyword: keyword
    return recipe


def _isolate(monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> None:
    """Replace every boundary the inherited constructor reaches outside its settings."""

    class IsolatedOrganiser:
        """Session lookup boundary with no external workspace state."""

        def __init__(self, **_: object) -> None:
            return None

        def session_list(self, *, silent: bool) -> tuple[str | bool, list[str]]:
            assert silent is True
            return False, []

        def close(self) -> None:
            return None

    monkeypatch.setattr(commonutils, "data_organiser", IsolatedOrganiser)
    monkeypatch.setattr(
        toolkit,
        "predict_product_path",
        lambda *_, **__: (str(tmpPath / "reduced" / "stare.fits"), "2024-01-02"),
    )
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda receivedLog, _: receivedLog)
    monkeypatch.setattr(toolkit, "get_calibrations_path", lambda **_: "calibrations")
    monkeypatch.setattr(
        toolkit,
        "utility_setup",
        lambda **_: (str(tmpPath / "qc"), str(tmpPath / "products")),
    )


def _settings(tmpPath: Path, **overrides: Any) -> dict[str, Any]:
    """Return the minimum settings the recipe constructor reads."""
    return {
        "workspace-root-dir": str(tmpPath),
        "instrument": "soxs",
        "data-extension": 0,
        "save-intermediate-products": False,
        "soxs-stare": dict(STARE_SETTINGS),
        **overrides,
    }


def _construct(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmpPath: Path,
    *,
    inventory: FrameInventory,
    calls: list[str],
    verbose: bool = False,
    settings: dict[str, Any] | None = None,
    inputFrames: str | list[str] | None = None,
    preparedFrames: object | None = None,
    recipeKwargs: dict[str, Any] | None = None,
) -> tuple[soxs_stare, dict[str, Any]]:
    """Construct a recipe for real against a stubbed set of files.

    **Return:**

    - the constructed recipe, and the keyword arguments `set_of_files`
      received.
    """
    _isolate(monkeypatch, tmpPath)
    _stub_basics(monkeypatch, calls)
    inventory.calls = calls

    sofArguments: dict[str, Any] = {}
    preparedFrames = object() if preparedFrames is None else preparedFrames
    realGetRecipeSettings = base_recipe.get_recipe_settings

    class StubSetOfFiles:
        """Set-of-files boundary returning the inventory under test."""

        def __init__(self, **kwargs: object) -> None:
            sofArguments.update(kwargs)
            calls.append("set_of_files")

        def get(self) -> tuple[FrameInventory, dict[str, Any]]:
            return inventory, {}

    def fake_prepare_frames(self: soxs_stare, save: bool = False) -> object:
        calls.append(f"prepare_frames(save={save})")
        return preparedFrames

    def recording_get_recipe_settings(self: soxs_stare) -> Any:
        calls.append("get_recipe_settings")
        return realGetRecipeSettings(self)

    monkeypatch.setattr(set_of_files_module, "set_of_files", StubSetOfFiles)
    monkeypatch.setattr(base_recipe, "prepare_frames", fake_prepare_frames)
    monkeypatch.setattr(base_recipe, "get_recipe_settings", recording_get_recipe_settings)

    recipe = soxs_stare(
        log=log,
        settings=_settings(tmpPath) if settings is None else settings,
        inputFrames=str(tmpPath / "2024-01-02_stare.sof") if inputFrames is None else inputFrames,
        verbose=verbose,
        turnOffMP=True,
        **(recipeKwargs or {}),
    )
    recipe.preparedFramesSentinel = preparedFrames
    return recipe, sofArguments


def test_the_constructor_establishes_the_attributes_the_reduction_reads(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A real construction leaves the prepared frames, the settings, the name template and the flags."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    recipe, _ = _construct(log, monkeypatch, tmp_path, inventory=inventory, calls=calls)

    # ASSERT
    assert recipe.inputFrames is recipe.preparedFramesSentinel
    assert recipe.supplementaryInput == {}
    assert recipe.imageType == "OBJECT"
    assert recipe.recipeName == "soxs-stare"
    assert recipe.recipeSettings is not recipe.settings["soxs-stare"]
    assert recipe.recipeSettings == STARE_SETTINGS
    assert recipe.sofName == "2024-01-02_stare"
    assert recipe.filenameTemplate == "2024-01-02_stare.fits"
    assert recipe.generateReponseCurve is False
    assert recipe.verbose is False


def test_the_constructor_reads_settings_then_collects_verifies_sorts_and_prepares(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The recipe settings are read before the set of files, and the frames are prepared last."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    _construct(log, monkeypatch, tmp_path, inventory=inventory, calls=calls)

    # ASSERT
    assert calls == [
        "get_recipe_settings",
        "set_of_files",
        "verify",
        "sort",
        "prepare_frames(save=False)",
    ]
    assert inventory.sortedBy == ["MJD-OBS"]


def test_the_set_of_files_receives_no_data_extension(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Unlike the other recipes, stare builds `set_of_files` without an `ext` argument."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []
    sofPath = str(tmp_path / "2024-01-02_stare.sof")

    # ACT
    recipe, sofArguments = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        settings=_settings(tmp_path, **{"data-extension": 1}),
    )

    # ASSERT
    assert set(sofArguments) == {"log", "settings", "inputFrames"}
    assert sofArguments["inputFrames"] == sofPath
    assert sofArguments["log"] is recipe.log
    assert sofArguments["settings"] is recipe.settings


def test_saving_intermediate_products_reaches_the_frame_preparation(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The `save-intermediate-products` setting is the `save` argument, nothing else."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        settings=_settings(tmp_path, **{"save-intermediate-products": True}),
    )

    # ASSERT
    assert calls[-1] == "prepare_frames(save=True)"


def test_a_verbose_construction_prints_the_raw_frame_summary(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Verbose mode prints the inventory summary after the verification announcements."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    _construct(log, monkeypatch, tmp_path, inventory=inventory, calls=calls, verbose=True)

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    assert printed[-4:] == [
        "\n# VERIFYING INPUT FRAMES",
        "# VERIFYING INPUT FRAMES - ALL GOOD",
        "# RAW INPUT FRAMES - SUMMARY",
        "SUMMARY TABLE",
    ]


def test_a_quiet_construction_prints_only_the_verification_announcements(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Without verbose mode the summary is not printed."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    _construct(log, monkeypatch, tmp_path, inventory=inventory, calls=calls)

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    assert printed[-2:] == ["\n# VERIFYING INPUT FRAMES", "# VERIFYING INPUT FRAMES - ALL GOOD"]
    assert "SUMMARY TABLE" not in printed


def test_a_list_of_frames_constructs_and_names_its_products_from_the_synthetic_name(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A list of frames reaches the stare constructor's body, and the synthetic name drives the template (DY-90)."""
    # ARRANGE
    frame = raw_fits(
        tmp_path / "object.fits",
        headerOverrides={"MJD-OBS": float(Time("2024-01-02T20:00:00", scale="utc").mjd), "SEQ_ARM": "VIS"},
    )
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    recipe, sofArguments = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        inputFrames=[str(frame)],
    )

    # ASSERT
    assert recipe.sofName == "soxs-stare_VIS_2024-01-02"
    assert recipe.filenameTemplate == "soxs-stare_VIS_2024-01-02.fits"
    assert sofArguments["inputFrames"] == [str(frame)]
    assert "set_of_files" in calls


class FramesWithFiles:
    """Prepared-frame collection stub exposing the `files_filtered` seam the naming fallback filters
    by image type, the same seam `filenamer` reads the selected path through.
    """

    def __init__(self, *, frames: list[tuple[str, dict[str, str]]]) -> None:
        self._frames = frames

    def files_filtered(self, *, include_path: bool, **filters: str) -> list[str]:
        assert include_path is True
        return [
            path
            for path, headerValues in self._frames
            if all(headerValues.get(key) == value for key, value in filters.items())
        ]


def _stare_keyword(log: Any, tag: str) -> str:
    """Return the real FITS header keyword a SOXS-instrument `soxs_stare` recipe resolves `tag` to."""
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get(tag)


def test_a_missing_set_of_files_name_names_products_from_the_object_frame_not_the_first_by_mjd(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """With no set-of-files name, the product is named from the OBJECT frame, not merely index 0.

    Pins the DY-111 review fix: `verify_input_frames` accepts calibration frames (bias, dark, flat,
    standards) alongside OBJECT frames, so the earlier "first prepared frame" fallback could silently
    name the product after a calibration frame. Here the earlier-MJD-OBS frame is a BIAS and the
    later-MJD-OBS frame is the OBJECT frame; only the OBJECT frame's header may drive the filename.
    """
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []
    calibrationPath = str(tmp_path / "bias_earlier_mjd.fits")
    objectPath = str(tmp_path / "object_later_mjd.fits")
    preparedFrames = FramesWithFiles(
        frames=[
            (calibrationPath, {_stare_keyword(log, "DPR_TYPE"): "BIAS", _stare_keyword(log, "DPR_TECH"): "IMAGE"}),
            (
                objectPath,
                {
                    _stare_keyword(log, "DPR_TYPE"): "OBJECT",
                    _stare_keyword(log, "DPR_TECH"): "ECHELLE,SLIT,STARE",
                },
            ),
        ]
    )
    objectFrame = synthetic_ccd(
        headerOverrides={
            "DPR_TYPE": "OBJECT",
            "DPR_TECH": "ECHELLE,SLIT,STARE",
            "OBJECT": "REAL TARGET",
        }
    )

    def unnamed_product_path(self: soxs_stare, log: Any, *_: object) -> None:
        self.sofName = False
        self.productPath = False
        self.startNightDate = "2024-01-02"
        self.log = log

    def fake_ccddata_read(path: str, **_: object) -> CCDData:
        assert path == objectPath
        return objectFrame

    monkeypatch.setattr(base_recipe, "_resolve_product_path", unnamed_product_path)
    monkeypatch.setattr(CCDData, "read", staticmethod(fake_ccddata_read))

    # ACT
    recipe, _ = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        preparedFrames=preparedFrames,
    )

    # ASSERT
    assert recipe.filenameTemplate == "2024.01.02T03.04.05.678_VIS_RO2_OBJECT_STARE_REAL_TARGET_SLIT.fits"
    assert calls[-1] == "prepare_frames(save=False)"


def test_a_missing_set_of_files_name_falls_back_to_the_first_frame_when_no_object_frame_exists(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """With no set-of-files name and no OBJECT/standard frame present, naming falls back to frame 0.

    A calibration-only input (e.g. building master calibrations without any science frame) must still
    resolve a filename, so the fallback stays but is only reached when no science-type frame exists.
    """
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []
    onlyCalibrationPath = str(tmp_path / "only_bias.fits")
    preparedFrames = FramesWithFiles(
        frames=[
            (
                onlyCalibrationPath,
                {_stare_keyword(log, "DPR_TYPE"): "BIAS", _stare_keyword(log, "DPR_TECH"): "IMAGE"},
            ),
        ]
    )
    calibrationFrame = synthetic_ccd()

    def unnamed_product_path(self: soxs_stare, log: Any, *_: object) -> None:
        self.sofName = False
        self.productPath = False
        self.startNightDate = "2024-01-02"
        self.log = log

    def fake_ccddata_read(path: str, **_: object) -> CCDData:
        assert path == onlyCalibrationPath
        return calibrationFrame

    monkeypatch.setattr(base_recipe, "_resolve_product_path", unnamed_product_path)
    monkeypatch.setattr(CCDData, "read", staticmethod(fake_ccddata_read))

    # ACT
    recipe, _ = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        preparedFrames=preparedFrames,
    )

    # ASSERT
    assert recipe.filenameTemplate == "2024.01.02T03.04.05.678_VIS_RO2_BIAS.fits"


NOD_SOF = "20251212T045200_VIS_1X1_1_NOD_OBJ_SLIT1_SOXS.sof"


def test_a_nod_sof_in_stare_mode_names_its_products_with_the_marker_and_keeps_its_database_name(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Stare mode marks the file-name template and the stem, and leaves the SOF name and recipe name alone (DY-2194)."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    recipe, _ = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        inputFrames=str(tmp_path / NOD_SOF),
        recipeKwargs={"reduceNodAsStare": True},
    )

    # ASSERT
    assert recipe.reduceNodAsStare is True
    assert recipe.productNameMarker == "_STAREMODE"
    assert recipe.sofName == NOD_SOF.replace(".sof", "")
    assert recipe.productStem == recipe.sofName + "_STAREMODE"
    assert recipe.filenameTemplate == recipe.sofName + "_STAREMODE.fits"
    assert recipe.recipeName == "soxs-stare"


def test_a_standard_nod_sof_in_stare_mode_reads_the_stare_standard_settings(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []
    stdSettings = {"sky-subtraction": {"subtract_sky": False}, "use_flat": False}

    # ACT
    recipe, _ = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        inputFrames=str(tmp_path / "20251212T045200_VIS_1X1_1_NOD_STD_SLIT1_SOXS.sof"),
        settings=_settings(tmp_path, **{"soxs-stare-std": stdSettings}),
        recipeKwargs={"reduceNodAsStare": True},
    )

    # ASSERT
    assert recipe.recipeName == "soxs-stare-std"
    assert recipe.recipeSettings == stdSettings


def test_a_stare_recipe_has_no_marker_and_is_not_in_nod_mode_by_default(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []

    # ACT
    recipe, _ = _construct(log, monkeypatch, tmp_path, inventory=inventory, calls=calls)

    # ASSERT
    assert recipe.reduceNodAsStare is False
    assert recipe.productNameMarker == ""
    assert recipe.productStem == recipe.sofName


def test_a_missing_set_of_files_name_names_a_stare_mode_product_from_the_nodding_frame_with_the_marker(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The header-derived template filters on the nodding technique in stare mode and carries the marker."""
    # ARRANGE
    inventory = FrameInventory()
    calls: list[str] = []
    nodPath = str(tmp_path / "nod_object.fits")
    stareKeywords = {_stare_keyword(log, "DPR_TYPE"): "OBJECT"}
    preparedFrames = FramesWithFiles(
        frames=[
            (nodPath, {**stareKeywords, _stare_keyword(log, "DPR_TECH"): "ECHELLE,SLIT,NODDING"}),
        ]
    )
    objectFrame = synthetic_ccd(
        headerOverrides={"DPR_TYPE": "OBJECT", "DPR_TECH": "ECHELLE,SLIT,NODDING", "OBJECT": "REAL TARGET"}
    )

    def unnamed_product_path(self: soxs_stare, log: Any, *_: object) -> None:
        self.sofName = False
        self.productPath = False
        self.startNightDate = "2024-01-02"
        self.log = log

    def fake_ccddata_read(path: str, **_: object) -> CCDData:
        assert path == nodPath
        return objectFrame

    monkeypatch.setattr(base_recipe, "_resolve_product_path", unnamed_product_path)
    monkeypatch.setattr(CCDData, "read", staticmethod(fake_ccddata_read))

    # ACT
    recipe, _ = _construct(
        log,
        monkeypatch,
        tmp_path,
        inventory=inventory,
        calls=calls,
        preparedFrames=preparedFrames,
        recipeKwargs={"reduceNodAsStare": True},
    )

    # ASSERT
    assert recipe.filenameTemplate.endswith("_STAREMODE.fits")
    assert "REAL_TARGET" in recipe.filenameTemplate


def test_a_nir_nod_sof_in_stare_mode_without_a_master_dark_is_refused_before_reduction(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The refusal names the dark, the stare flag and key, and the command that adds the dark."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    _stub_basics(
        monkeypatch,
        imageTechniques=["ECHELLE,SLIT,NODDING"],
        imageCategories=["MASTER_FLAT_NIR", "DISP_TAB_NIR"],
        arm="NIR",
    )

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == (
        "NIR nodding frames reduced in stare mode (`--stare` or `reduce-as-stare`) need a master dark "
        "(MASTER_DARK_NIR) in the SOF, because no A-B difference removes the dark. Run `soxspipe prep --refresh` "
        "to add it to the NIR nod SOFs, or reduce without `--stare`."
    )


def test_the_nir_off_frame_does_not_stand_in_for_the_master_dark_in_stare_mode(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    _stub_basics(
        monkeypatch,
        imageTypes=["OBJECT"],
        imageTechniques=["ECHELLE,SLIT,NODDING", "IMAGE"],
        imageCategories=["MASTER_FLAT_NIR"],
        arm="NIR",
    )

    # ACT / ASSERT
    with pytest.raises(TypeError, match="MASTER_DARK_NIR"):
        recipe.verify_input_frames()


def test_a_nir_nod_sof_in_stare_mode_with_a_master_dark_passes(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    _stub_basics(
        monkeypatch,
        imageTypes=["OBJECT"],
        imageTechniques=["ECHELLE,SLIT,NODDING"],
        imageCategories=["MASTER_FLAT_NIR", "MASTER_DARK_NIR"],
        arm="NIR",
    )

    # ACT
    recipe.verify_input_frames()

    # ASSERT
    assert recipe.imageType == "OBJECT"


def test_a_nir_stare_sof_without_a_master_dark_still_passes_outside_stare_mode(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The dark requirement belongs to the stare mode of nodding frames only."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageCategories=["MASTER_FLAT_NIR"], arm="NIR")

    # ACT
    recipe.verify_input_frames()

    # ASSERT
    assert recipe.reduceNodAsStare is False


@pytest.mark.parametrize("arm", ["UVB", "VIS"])
def test_a_uvb_or_vis_nod_sof_in_stare_mode_needs_no_master_dark(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    arm: str,
) -> None:
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    _stub_basics(
        monkeypatch,
        imageTechniques=["ECHELLE,SLIT,NODDING"],
        imageCategories=[f"MASTER_BIAS_{arm}", f"DISP_TAB_{arm}"],
        arm=arm,
    )

    # ACT
    recipe.verify_input_frames()

    # ASSERT
    assert recipe.imageType == "OBJECT"


NOD_FRAME_HEADERS = {"DPR_TECH": "ECHELLE,SLIT,NODDING"}


@pytest.mark.parametrize(
    ("frameType", "isStandard"),
    [("OBJECT", False), ("OBJECT,ASYNC", False), ("STD,FLUX", True), ("STD,TELLURIC", False)],
)
def test_stare_mode_reads_the_nodding_frames_as_stare_frames(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    frameType: str,
    isStandard: bool,
) -> None:
    """Each science type is read at the nodding technique, and `--no-stack` can then extract frames on their own."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    recipe.generateReponseCurve = False
    kw = recipe.kw
    recipe.inputFrames = FramesWithFiles(
        frames=[("/data/a_pre.fits", {kw("DPR_TYPE"): frameType, kw("DPR_TECH"): "ECHELLE,SLIT,NODDING"})]
    )
    reads: list[str] = []

    def fake_read(path: str, **_: object) -> str:
        reads.append(path)
        return "frame"

    monkeypatch.setattr(CCDData, "read", staticmethod(fake_read))

    # ACT
    frames, names = recipe._read_stare_object_frames(kw)

    # ASSERT
    assert reads == ["/data/a_pre.fits"]
    assert (frames, names) == (["frame"], ["a.fits"])
    assert recipe.readStareFrames is True
    assert recipe.generateReponseCurve is isStandard


def test_stare_mode_ignores_frames_of_the_stare_technique(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    recipe.reduceNodAsStare = True
    recipe.generateReponseCurve = False
    kw = recipe.kw
    recipe.inputFrames = FramesWithFiles(
        frames=[("/data/a_pre.fits", {kw("DPR_TYPE"): "OBJECT", kw("DPR_TECH"): "ECHELLE,SLIT,STARE"})]
    )
    monkeypatch.setattr(CCDData, "read", staticmethod(lambda path, **_: "frame"))

    # ACT
    frames, _ = recipe._read_stare_object_frames(kw)

    # ASSERT
    assert frames == []
    assert recipe.readStareFrames is False


def test_a_vis_object_frame_with_its_calibrations_passes(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verification is silent for a UVB/VIS object frame with a master bias and dispersion table."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageTypes=["OBJECT", "BIAS"])

    # ACT
    recipe.verify_input_frames()

    # ASSERT
    assert recipe.imageType == "OBJECT"
    assert [message for level, message in log.messages if level == "print"] == []


def test_an_unexpected_vis_image_type_is_rejected_by_name(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A UVB/VIS frame of an unlisted type raises the UVB/VIS message naming that type."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageTypes=["OBJECT", "LAMP,WAVE"])

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == _uvb_vis_message("VIS", "LAMP,WAVE")


def test_the_last_unexpected_image_type_is_the_one_reported(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Each unexpected type overwrites the message, so the last one in the list is named."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageTypes=["LAMP,WAVE", "LAMP,FMTCHK"], arm="UVB")

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == _uvb_vis_message("UVB", "LAMP,FMTCHK")


@pytest.mark.parametrize(
    ("categories", "missing"),
    [
        (["DISP_TAB_VIS"], "MASTER_BIAS_VIS"),
        (["MASTER_BIAS_VIS"], "DISP_TAB_VIS"),
        ([], "DISP_TAB_VIS"),
    ],
)
def test_a_vis_set_without_a_master_bias_or_dispersion_table_is_rejected(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    categories: list[str],
    missing: str,
) -> None:
    """A missing calibration is named; when both are missing, the dispersion table is."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageCategories=categories)

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == _uvb_vis_message("VIS", missing)


def test_a_rejection_prints_the_error_banner_and_the_frame_summary(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Before raising, the recipe prints the error banner, the inventory summary and a blank line."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageCategories=[])

    # ACT / ASSERT
    with pytest.raises(TypeError):
        recipe.verify_input_frames()

    printed = [message for level, message in log.messages if level == "print"]
    assert printed == ["# VERIFYING INPUT FRAMES - **ERROR**\n", "SUMMARY TABLE", ""]


@pytest.mark.parametrize(
    ("imageTypes", "imageTechniques"),
    [
        (["OBJECT", "DARK"], ["ECHELLE,SLIT,STARE", "IMAGE"]),
        (["STD,FLUX"], ["ECHELLE,SLIT,NODDING"]),
        (["OBJECT,ASYNC", "LAMP,FLAT"], ["ECHELLE,SLIT", "ECHELLE,MULTI-PINHOLE"]),
        (["STD,TELLURIC"], ["ECHELLE,SLIT,STARE"]),
    ],
)
def test_a_nir_set_of_listed_types_and_techniques_passes(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    imageTypes: list[str],
    imageTechniques: list[str],
) -> None:
    """The NIR branch accepts every listed type and technique and needs no calibration categories."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(
        monkeypatch,
        imageTypes=imageTypes,
        imageTechniques=imageTechniques,
        imageCategories=[],
        arm="NIR",
    )

    # ACT
    recipe.verify_input_frames()

    # ASSERT
    assert recipe.imageType == imageTypes[0]


def test_an_unexpected_nir_image_type_is_rejected_by_name(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A NIR frame of an unlisted type raises the NIR message prefixed with the type it found."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageTypes=["OBJECT", "BIAS"], arm="NIR")

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == f"Found a BIAS file. {NIR_EXPECTED_INPUT}"


def test_an_unexpected_nir_technique_is_rejected_by_name(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A NIR frame of an unlisted technique raises the NIR message naming the technique."""
    # ARRANGE
    recipe = _unconstructed_recipe(log)
    _stub_basics(monkeypatch, imageTechniques=["ECHELLE,SLIT,OFFSET"], arm="NIR")

    # ACT / ASSERT
    with pytest.raises(TypeError) as raised:
        recipe.verify_input_frames()

    assert str(raised.value) == (f"{NIR_EXPECTED_INPUT} The sof file is missing a ECHELLE,SLIT,OFFSET frame.")


@pytest.mark.parametrize(
    ("settings", "shouldPass"),
    [({"PAE": True}, True), ({"PAE": False}, False), ({}, False)],
)
def test_the_pae_setting_admits_the_nir_flat_lamp_pinhole_frame(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    settings: dict[str, Any],
    shouldPass: bool,
) -> None:
    """Only a true `PAE` setting adds `FLAT,LAMP` and `ECHELLE,PINHOLE` to the NIR lists."""
    # ARRANGE
    recipe = _unconstructed_recipe(log, settings=settings)
    _stub_basics(
        monkeypatch,
        imageTypes=["FLAT,LAMP"],
        imageTechniques=["ECHELLE,PINHOLE"],
        imageCategories=[],
        arm="NIR",
    )

    # ACT / ASSERT
    if shouldPass:
        recipe.verify_input_frames()
        assert recipe.imageType == "FLAT,LAMP"
    else:
        with pytest.raises(TypeError) as raised:
            recipe.verify_input_frames()
        assert str(raised.value) == f"Found a FLAT,LAMP file. {NIR_EXPECTED_INPUT}"


class SpillingExtractor:
    """Stand-in for `horne_extraction` that reports a chosen slit-edge verdict."""

    traceFallback = False
    flatPassHandoff = "flat-pass hand-off"
    # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
    joinRatios = ()
    curveSamples = ()
    # A STAND-IN THAT HAS NO TRACE TABLE KEEPS NO 2D SPECTRUM, LIKE AN EXTRACTION THAT FOUND NO TRACE
    orderPixelTable = None

    def __init__(
        self,
        slitEdgeOrders: list[tuple[int, float, float, float]],
        nearSlitEdgeOrders: list[tuple[int, float, float, float]] = (),
        **_: object,
    ) -> None:
        self.slitEdgeOrders = slitEdgeOrders
        self.nearSlitEdgeOrders = list(nearSlitEdgeOrders)
        self.extractionNotes = []

    def extract(self) -> tuple[str, str, str, dict[str, float], str]:
        return "qc", "products", "mergedSpectrum", {"10-11": 501.0}, "extraction.fits"


def _produce_product_recipe(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    *,
    slitEdgeOrders: list[tuple[int, float, float, float]],
    generateResponseCurve: bool,
    responseFailure: bool = False,
    nearSlitEdgeOrders: list[tuple[int, float, float, float]] = (),
    recipeSettings: dict[str, Any] | None = None,
) -> tuple[soxs_stare, dict[str, Any]]:
    """Return a recipe whose `produce_product` runs for real over recorded collaborators.

    **Return:**

    - the recipe, and a dictionary recording the `clean_up` and `_generate_response_curve` calls.
    """
    calls: dict[str, Any] = {"clean_up": [], "response": 0, "responseArgs": [], "extractorKwargs": []}
    frame = synthetic_ccd()
    recipe = soxs_stare.__new__(soxs_stare)
    recipe.log = log
    recipe.arm = "VIS"
    recipe.detectorParams = {"ron": 3.0}
    recipe.kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get
    recipe.settings = {}
    recipe.recipeSettings = {"sky-subtraction": {"subtract_sky": True}, "use_flat": True, **(recipeSettings or {})}
    recipe.recipeName = "soxs-stare"
    recipe.sofName = "stare"
    recipe.startNightDate = "2024-01-02"
    recipe.debug = False
    recipe.turnOffMP = True
    recipe.qc = "qc"
    recipe.products = "products"
    recipe.generateReponseCurve = generateResponseCurve
    recipe._read_stare_object_frames = lambda kw: ([frame], ["frame.fits"])
    recipe.clip_and_stack_with_counts = lambda **_: counted(frame)
    recipe._read_calibration_frames = lambda kw, arm: (frame, frame, frame)
    recipe._locate_calibration_tables = lambda kw, arm: ("orders.fits", "disp.fits", "map.fits", None)
    recipe.detrend = lambda **_: frame
    recipe.update_fits_keywords = lambda **_: None
    recipe._subtract_sky = lambda *_: (frame, frame, "product.fits")
    recipe._unflatten_sky_subtracted_frame = lambda *_: frame
    recipe._report_unwritten_2d = lambda: None
    recipe._plot_merged_spectrum_qcs = lambda *_: None
    recipe.report_output = lambda: "qcTable"
    recipe.clean_up = lambda forceFail=False: calls["clean_up"].append(forceFail)

    def generate_response_curve(*args: object, **_: object) -> bool:
        calls["response"] += 1
        calls["responseArgs"].append(args)
        return responseFailure

    recipe._generate_response_curve = generate_response_curve
    monkeypatch.setattr(toolkit, "quicklook_image", lambda **_: None)
    monkeypatch.setattr(
        commonutils,
        "horne_extraction",
        lambda **kwargs: (
            calls["extractorKwargs"].append(kwargs) or SpillingExtractor(slitEdgeOrders, nearSlitEdgeOrders, **kwargs)
        ),
    )
    return recipe, calls


SPILLED_ORDERS = [(11, 538.0, 675.0, 0.96)]


def test_a_standard_star_that_spills_over_the_slit_edge_fails_the_recipe_and_logs_why(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The response-curve branch forces failure on a spill, even when the response itself passed."""
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log, monkeypatch, slitEdgeOrders=SPILLED_ORDERS, generateResponseCurve=True, responseFailure=False
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls["response"] == 1
    assert len(calls["clean_up"]) == 1
    assert "N ORDERS SLIT EDGE" in calls["clean_up"][0]
    errors = [message for level, message in log.messages if level == "error"]
    assert len(errors) == 1
    assert "standard star spills over the slit edge" in errors[0]
    assert "will not be used to flux-calibrate" in errors[0]


NEAR_EDGE_ORDERS = [(1, 538.0, 675.0, 0.96)]
MARGIN_SETTINGS = {"slit-end-margin-arcsec": 1.2}


def test_a_standard_star_within_the_slit_end_margin_fails_the_recipe_and_says_why(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-2509: the margin check fails the standard as a spill does, even when the response itself passed."""
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log,
        monkeypatch,
        slitEdgeOrders=[],
        nearSlitEdgeOrders=NEAR_EDGE_ORDERS,
        generateResponseCurve=True,
        recipeSettings=MARGIN_SETTINGS,
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls["response"] == 1
    assert len(calls["clean_up"]) == 1
    assert "N ORDERS NEAR SLIT EDGE" in calls["clean_up"][0]
    errors = [message for level, message in log.messages if level == "error"]
    assert len(errors) == 1
    assert "slit image moves with the rotator" in errors[0]
    assert "slit-end-margin-arcsec" in errors[0]
    assert "will not be used to flux-calibrate" in errors[0]


def test_a_standard_star_that_spills_and_is_within_the_margin_logs_both_failures(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log,
        monkeypatch,
        slitEdgeOrders=SPILLED_ORDERS,
        nearSlitEdgeOrders=NEAR_EDGE_ORDERS,
        generateResponseCurve=True,
        recipeSettings=MARGIN_SETTINGS,
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    errors = [message for level, message in log.messages if level == "error"]
    [failure] = calls["clean_up"]
    assert "N ORDERS SLIT EDGE" in failure
    assert "N ORDERS NEAR SLIT EDGE" in failure
    assert any("spills over the slit edge" in message for message in errors)
    assert any("slit image moves with the rotator" in message for message in errors)


def test_a_science_frame_within_the_slit_end_margin_is_not_failed_and_gets_no_margin(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-2509: only flux standards get the margin, so a science frame never gets it, even when the setting is set."""
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log,
        monkeypatch,
        slitEdgeOrders=[],
        nearSlitEdgeOrders=NEAR_EDGE_ORDERS,
        generateResponseCurve=False,
        recipeSettings=MARGIN_SETTINGS,
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    assert [kwargs["slitEndMarginArcsec"] for kwargs in calls["extractorKwargs"]] == [None]
    assert calls["response"] == 0
    assert calls["clean_up"] == [False]
    assert [message for level, message in log.messages if level == "error"] == []


@pytest.mark.parametrize(("setting", "expected"), [(1.2, 1.2), (None, None)], ids=["margin-set", "margin-null"])
def test_a_standard_star_extraction_gets_the_margin_of_its_recipe_settings(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    setting: float | None,
    expected: float | None,
) -> None:
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log,
        monkeypatch,
        slitEdgeOrders=[],
        generateResponseCurve=True,
        recipeSettings={"slit-end-margin-arcsec": setting},
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    assert [kwargs["slitEndMarginArcsec"] for kwargs in calls["extractorKwargs"]] == [expected]


def test_a_centred_standard_star_keeps_the_response_verdict(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """With no spill, the recipe fails only when the response function says so."""
    # ARRANGE
    passing, passingCalls = _produce_product_recipe(
        log, monkeypatch, slitEdgeOrders=[], generateResponseCurve=True, responseFailure=False
    )
    failing, failingCalls = _produce_product_recipe(
        log, monkeypatch, slitEdgeOrders=[], generateResponseCurve=True, responseFailure=True
    )

    # ACT
    passing.produce_product()
    failing.produce_product()

    # ASSERT
    assert passingCalls["clean_up"] == [False]
    assert failingCalls["clean_up"] == [True]
    assert [message for level, message in log.messages if level == "error"] == []


def test_the_response_curve_gets_the_flat_extraction_hand_off(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: the not-flattened response extraction reuses the flattened extraction's sky shifts."""
    # ARRANGE
    recipe, calls = _produce_product_recipe(log, monkeypatch, slitEdgeOrders=[], generateResponseCurve=True)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls["responseArgs"][0][-1] == SpillingExtractor.flatPassHandoff


def test_the_not_flattened_response_extraction_is_handed_the_flat_pass(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: `_generate_response_curve` builds its not-flattened extractor with the flat pass's hand-off."""
    # ARRANGE
    built: list[dict[str, Any]] = []

    class RecordingExtractor:
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()

        def __init__(self, **kwargs: object) -> None:
            built.append(kwargs)

        def extract(self) -> tuple[str, str, None, None, str]:
            return "qc", "products", None, None, "notflat.fits"

    class StubResponse:
        def __init__(self, **_: object) -> None:
            pass

        def get(self) -> tuple[str, str, bool]:
            return "qc", "products", False

    monkeypatch.setattr(commonutils, "horne_extraction", RecordingExtractor)
    monkeypatch.setattr(commonutils, "response_function", StubResponse)
    recipe = soxs_stare.__new__(soxs_stare)
    recipe.log = log
    recipe.detectorParams = {"ron": 3.0}
    recipe.settings = {}
    recipe.recipeSettings = {}
    recipe.recipeName = "soxs-stare"
    recipe.sofName = "stare"
    recipe.startNightDate = "2024-01-02"
    recipe.debug = False
    recipe.turnOffMP = True
    recipe.qc = "qc"
    recipe.products = "products"
    recipe.scienceHeaders = []
    recipe.kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get
    handoff = object()

    # ACT: THE RESPONSE TAKES THE EXPOSURE TIME OF A FRAME OF THE STANDARD (DY-2356)
    recipe._generate_response_curve(
        "frame",
        "sky",
        "map.fits",
        "disp.fits",
        "flat.fits",
        {},
        handoff,
        objectFrames=[CCDData([[1.0]], unit="electron", meta={"EXPTIME": 30.0})],
    )

    # ASSERT
    assert len(built) == 1
    assert built[0]["notFlattened"] is True
    assert built[0]["flatPass"] is handoff


def _sky_call_recorder(recipe: soxs_stare) -> list[tuple[Any, ...]]:
    """Replace `_subtract_sky` with a double that records its positional arguments."""
    skyCalls: list[tuple[Any, ...]] = []

    def record_sky_call(*args: Any) -> tuple[Any, Any, str]:
        skyCalls.append(args)
        return args[0], args[0], "product.fits"

    recipe._subtract_sky = record_sky_call
    return skyCalls


def test_the_master_flat_is_passed_to_the_sky_subtraction_when_the_flat_is_used(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1517: the sky fit needs the flat to weight its pixels and to leave out the low-flat ones."""
    # ARRANGE
    recipe, _ = _produce_product_recipe(log, monkeypatch, slitEdgeOrders=[], generateResponseCurve=False)
    skyCalls = _sky_call_recorder(recipe)
    masterFlat = recipe._read_calibration_frames(recipe.kw, "VIS")[2]

    # ACT
    recipe.produce_product()

    # ASSERT
    [args] = skyCalls
    assert args[5] is masterFlat


@pytest.mark.parametrize("useFlat", [False, None], ids=["use-flat-off", "use-flat-missing"])
def test_no_master_flat_is_passed_to_the_sky_subtraction_when_the_flat_is_not_used(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    useFlat: bool | None,
) -> None:
    """With `use_flat` off or absent the frame is not flat-fielded, so the sky fit gets no flat (DY-1517)."""
    # ARRANGE
    recipe, _ = _produce_product_recipe(log, monkeypatch, slitEdgeOrders=[], generateResponseCurve=False)
    skyCalls = _sky_call_recorder(recipe)
    if useFlat is None:
        del recipe.recipeSettings["use_flat"]
    else:
        recipe.recipeSettings["use_flat"] = useFlat

    # ACT
    recipe.produce_product()

    # ASSERT
    [args] = skyCalls
    assert args[5] is None


def test_a_science_frame_that_spills_over_the_slit_edge_is_not_failed(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only flux standards are failed on a spill; for a science frame the recipe adds no error of its own."""
    # ARRANGE
    recipe, calls = _produce_product_recipe(
        log, monkeypatch, slitEdgeOrders=SPILLED_ORDERS, generateResponseCurve=False
    )

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls["response"] == 0
    assert calls["clean_up"] == [False]
    assert [message for level, message in log.messages if level == "error"] == []


def test_slit_illumination_offset_qc_names_soxs_vis_orders_by_number_and_band(log: Any) -> None:
    import pandas as pd

    from soxspipe.commonutils.slit_illumination_offsets import resolved_offset

    recipe = object.__new__(soxs_stare)
    recipe.log = log
    recipe.arm = "VIS"
    recipe.recipeName = "soxs-stare"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.qc = pd.DataFrame()
    resolved = {1: resolved_offset(0.5, 0.02, "measured"), 4: resolved_offset(-0.25, 0.02, "partner")}

    recipe._record_slit_illumination_qcs(resolved, isSoxs=True)

    offsetRows = recipe.qc.loc[recipe.qc["qc_name"].str.startswith("SLIT ILLUM OFFSET")]
    assert offsetRows["qc_name"].tolist() == ["SLIT ILLUM OFFSET O1", "SLIT ILLUM OFFSET O4"]
    assert offsetRows["qc_comment"].tolist() == ["Slit offset of order 1 (r)", "Slit offset of order 4 (i)"]
    sourceRows = recipe.qc.loc[recipe.qc["qc_name"].str.endswith("SLIT ILLUM SRC")]
    assert sourceRows["qc_name"].tolist() == ["ORD1 SLIT ILLUM SRC", "ORD4 SLIT ILLUM SRC"]
    assert sourceRows["qc_value"].tolist() == ["measured", "partner"]
