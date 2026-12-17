"""Contracts for the shifts the rotator-flexure model applies in the Horne extraction (DY-2486).

The model fills in for an order that the sky lines could not shift (the fallback), and for a frame whose skyline tuning
was skipped: switched off in the settings, or because the arc is attached. The expected shifts are worked by hand from
the ruling's coefficients, at ``ABSROT`` 90 degrees against a daytime arc: VIS r -1.272 px, VIS i -0.896 px and NIR
-1.08 px.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.horne_extraction import FlatPassHandoff, horne_extraction
from soxspipe.commonutils.rotator_flexure import SOURCE_FLEXURE
from tests.unit._horne_nir_scene import DISPERSION as NIR_DISPERSION
from tests.unit._horne_nir_scene import ORDERS as NIR_ORDERS
from tests.unit._horne_nir_scene import build_extractor as build_nir_extractor
from tests.unit._horne_nir_scene import build_orders as build_nir_orders
from tests.unit._horne_vis_scene import KEYWORDS, build_extractor, build_sky_scene, qc_by_name, vis_parameters

pytestmark = pytest.mark.unit

TUNING_SETTING = "tune-wavelength-to-skylines"
MODEL_SETTING = "apply-flexure-model"
SCIENCE_DEG = 90.0
VIS_R_PX, VIS_I_PX, NIR_PX = -1.272, -0.896, -1.08
VIS_R_RMS_PX, VIS_I_RMS_PX, NIR_RMS_PX = 0.45, 0.56, 0.70
# VIS i F(90) - F(85.5) = -0.896 - (0.55 - 1.115 cos 85.5 - 1.446 sin 85.5) = 0.0831 px, AND r: -1.272 - (-1.3299)
ARC_DEG = 85.5
VIS_I_DIFFERENTIAL_PX = 0.0831
VIS_R_DIFFERENTIAL_PX = 0.0579
# NIR F(90) - F(85.5) = -1.08 - (-3.17 + 2.64 cos 85.5 + 2.09 sin 85.5) = -0.2007 px
NIR_DIFFERENTIAL_PX = -0.2007
VIS_ATTACHED_ARC_ERROR_NM, VIS_UNTUNED_ERROR_NM, NIR_UNTUNED_ERROR_NM = 0.0051, 0.0754, 0.2191


def _header(absrot: float | None, start: float | None = None) -> fits.Header:
    header = fits.Header()
    if absrot is not None:
        header[KEYWORDS["ABSROT"]] = absrot
        header[KEYWORDS["PAR_ANG_START"]] = -85.867
    if start is not None:
        header[KEYWORDS["ABSROT_START"]] = start
    return header


def _on_sky(extractor: horne_extraction, science: fits.Header, arc: fits.Header) -> horne_extraction:
    extractor.skySubtractedFrame = SimpleNamespace(header=science)
    extractor._dispersion_map_header = lambda: arc
    return extractor


def _vis(log, tmp_path, settings=None, science=None, arc=None, **kwargs) -> horne_extraction:
    extractor = build_extractor(log, tmp_path, {}, **kwargs)
    extractor.recipeSettings = settings or {}
    return _on_sky(extractor, _header(SCIENCE_DEG) if science is None else science, arc or fits.Header())


def _nir(log, tmp_path, settings=None, science=None, arc=None, **kwargs) -> horne_extraction:
    extractor = build_nir_extractor(log, tmp_path, **kwargs)
    extractor.recipeSettings = {**extractor.recipeSettings, **(settings or {})}
    arcHeader = fits.Header({"ESO QC Y RES MEDIAN": 0.2}) if arc is None else arc
    return _on_sky(extractor, _header(SCIENCE_DEG) if science is None else science, arcHeader)


def _attach(extractor: horne_extraction) -> horne_extraction:
    extractor._arc_attachment = lambda: (1.0, 4.5)
    return extractor


def _value(extractor: horne_extraction, name: str):
    return qc_by_name(extractor, name)["qc_value"]


def _names(extractor: horne_extraction) -> set[str]:
    return set(extractor.qc["qc_name"])


def _dispersion(extractor: horne_extraction, scene: pd.DataFrame, order: int) -> float:
    return extractor._signed_order_dispersions(scene, [order])[order]


def _moved_nm(before: pd.DataFrame, after: pd.DataFrame, order: int) -> np.ndarray:
    return (
        (after.loc[after["order"] == order, "wavelengthMean"]).to_numpy()
        - (before.loc[before["order"] == order, "wavelengthMean"]).to_numpy()
    )


def _assert_shift(extractor, before, after, order: int, shiftPx: float, errorNm: float) -> None:
    """The order moved by the shift, and its four cards say so."""
    dispersion = _dispersion(extractor, before, order)
    assert _moved_nm(before, after, order) == pytest.approx(-dispersion * shiftPx, abs=1e-4)
    assert _value(extractor, f"SKY SHIFT O{order}") == pytest.approx(-dispersion * shiftPx, abs=1e-3)
    assert _value(extractor, f"SKY SHIFT O{order} PX") == pytest.approx(shiftPx, abs=1e-3)
    assert _value(extractor, f"SKY SHIFT O{order} SRC") == "model"
    assert _value(extractor, f"SKY SHIFT O{order} ERR") == pytest.approx(errorNm, abs=1e-5)


def _assert_unshifted(extractor, before, after, order: int) -> None:
    assert _moved_nm(before, after, order) == pytest.approx(0.0)
    assert _value(extractor, f"SKY SHIFT O{order}") == 0.0
    assert _value(extractor, f"SKY SHIFT O{order} SRC") == "none"


def test_refused_vis_i_order_takes_the_model_shift_and_the_model_rms(log, tmp_path) -> None:
    # ARRANGE: NO SKY LINES IN i
    extractor = _vis(log, tmp_path)
    scene = build_sky_scene(iHeight=0.0)

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    errorNm = VIS_I_RMS_PX * abs(_dispersion(extractor, scene, 4))
    _assert_shift(extractor, scene, tuned, 4, VIS_I_PX, errorNm)
    assert extractor.skyShiftSources[4] == "model"
    assert extractor.skyShiftsNm[4] == pytest.approx(-_dispersion(extractor, scene, 4) * VIS_I_PX, abs=1e-4)


def test_u_and_g_stay_unshifted_when_i_takes_the_model_shift(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path)
    scene = build_sky_scene(iHeight=0.0)

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT: THE DY-1608 GUARDS REFUSE A u/g PREDICTION FROM AN i ORDER THAT WAS NOT MEASURED
    assert _value(extractor, "UG SHIFT SOURCE") == "none"
    for order in (2, 3):
        _assert_unshifted(extractor, scene, tuned, order)


def test_a_modelled_order_records_the_prediction_and_no_residual(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_sky_scene(iHeight=0.0), "VIS")

    # ASSERT: NOTHING WAS MEASURED IN i, SO THERE IS NO RESIDUAL
    assert _value(extractor, "SKY FLEX PRED PX") == pytest.approx(VIS_I_PX, abs=1e-3)
    assert "SKY FLEX RESID PX" not in _names(extractor)


def _restores_todays_output(log, tmp_path, build, scene, arm: str, **cases) -> None:
    """The scene gives the spectrum and the sky-shift cards of an extraction whose detector has no flexure model."""
    (tmp_path / "case").mkdir()
    (tmp_path / "reference").mkdir()
    case = build(log, tmp_path / "case", **cases)
    reference = build(log, tmp_path / "reference", **cases)
    parameters = {k: v for k, v in reference.detectorParams.items() if k != "rotator-flexure-model"}
    reference.detectorParams = parameters

    # ACT
    caseTuned = case._tune_or_skip(scene.copy(), arm)
    referenceTuned = reference._tune_or_skip(scene.copy(), arm)

    # ASSERT
    pd.testing.assert_frame_equal(caseTuned, referenceTuned)
    columns = ["qc_name", "qc_value", "qc_comment"]
    pd.testing.assert_frame_equal(case.qc[columns], reference.qc[columns])
    assert case.skyShiftsNm == reference.skyShiftsNm


@pytest.mark.parametrize(
    "case",
    [{"science": _header(None)}, {"science": _header(0.0)}, {"settings": {MODEL_SETTING: False}}],
    ids=["no ABSROT", "0/0 placeholder", "model switched off"],
)
@pytest.mark.parametrize("tuning", [True, False])
def test_vis_frame_the_model_cannot_serve_keeps_its_output(log, tmp_path, case, tuning) -> None:
    # ARRANGE
    if "science" in case and KEYWORDS["ABSROT"] in case["science"]:
        case["science"][KEYWORDS["PAR_ANG_START"]] = 0.0
    settings = {TUNING_SETTING: tuning, **case.get("settings", {})}

    # ACT / ASSERT
    _restores_todays_output(log, tmp_path, _vis, build_sky_scene(iHeight=0.0), "VIS", **{**case, "settings": settings})


@pytest.mark.parametrize("case", [{"science": _header(None)}, {"settings": {MODEL_SETTING: False}}])
def test_nir_frame_the_model_cannot_serve_keeps_its_output(log, tmp_path, case) -> None:
    # ACT / ASSERT
    _restores_todays_output(log, tmp_path, _nir, build_nir_orders(linesOnly=[]), "NIR", **case)


def test_tuning_switched_off_applies_the_model_to_r_and_i_only(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings={TUNING_SETTING: False})
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    assert _value(extractor, "SKY TUNING") == "skipped: switched off"
    _assert_shift(extractor, scene, tuned, 1, VIS_R_PX, VIS_R_RMS_PX * abs(_dispersion(extractor, scene, 1)))
    _assert_shift(extractor, scene, tuned, 4, VIS_I_PX, VIS_I_RMS_PX * abs(_dispersion(extractor, scene, 4)))
    for order in (2, 3):
        _assert_unshifted(extractor, scene, tuned, order)
        assert _value(extractor, f"SKY SHIFT O{order} ERR") == VIS_UNTUNED_ERROR_NM
    assert _value(extractor, "SKY FLEX PRED PX") == _value(extractor, "SKY SHIFT O4 PX")
    assert "SKY FLEX RESID PX" not in _names(extractor)


def test_nir_tuning_switched_off_applies_the_model_to_every_order(log, tmp_path) -> None:
    # ARRANGE
    extractor = _nir(log, tmp_path, settings={TUNING_SETTING: False})
    scene = build_nir_orders()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "NIR")

    # ASSERT
    for order in NIR_ORDERS:
        _assert_shift(extractor, scene, tuned, order, NIR_PX, NIR_RMS_PX * abs(NIR_DISPERSION))
        assert _value(extractor, "SKY FLEX PRED PX") == _value(extractor, f"SKY SHIFT O{order} PX")


def test_attached_vis_arc_applies_the_differential_and_keeps_the_attached_arc_error(log, tmp_path) -> None:
    # ARRANGE
    extractor = _attach(_vis(log, tmp_path, arc=_header(ARC_DEG)))
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    assert _value(extractor, "SKY TUNING") == "skipped: attached arc"
    _assert_shift(extractor, scene, tuned, 1, VIS_R_DIFFERENTIAL_PX, VIS_ATTACHED_ARC_ERROR_NM)
    _assert_shift(extractor, scene, tuned, 4, VIS_I_DIFFERENTIAL_PX, VIS_ATTACHED_ARC_ERROR_NM)
    for order in (2, 3):
        _assert_unshifted(extractor, scene, tuned, order)


def test_attached_nir_arc_applies_the_differential_and_keeps_the_untuned_error(log, tmp_path) -> None:
    # ARRANGE
    extractor = _attach(_nir(log, tmp_path, arc=_header(ARC_DEG)))
    scene = build_nir_orders()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "NIR")

    # ASSERT
    for order in NIR_ORDERS:
        _assert_shift(extractor, scene, tuned, order, NIR_DIFFERENTIAL_PX, NIR_UNTUNED_ERROR_NM)


def test_attached_arc_differential_uses_the_mid_exposure_angle(log, tmp_path) -> None:
    # ARRANGE: THE FRAME TURNS FROM 85 TO 95 DEGREES, SO ITS MIDDLE IS AT 90
    extractor = _attach(_vis(log, tmp_path, science=_header(95.0, start=85.0), arc=_header(ARC_DEG)))

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert _value(extractor, "SKY SHIFT O4 PX") == pytest.approx(VIS_I_DIFFERENTIAL_PX, abs=1e-3)


@pytest.mark.parametrize("attached", [True, False])
def test_the_not_flattened_pass_gets_the_model_shifts(log, tmp_path, attached) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings={TUNING_SETTING: False}, arc=_header(ARC_DEG))
    if attached:
        extractor = _attach(extractor)
        extractor.recipeSettings = {}
    extractor.notFlattened = False
    extractor.objectTracePath = None
    scene = build_sky_scene()
    flattened = extractor._correct_wavelengths(scene.copy(), "VIS")
    (tmp_path / "second").mkdir()
    second = _vis(log, tmp_path / "second")
    second.notFlattened, second.flatPass = True, extractor.flatPassHandoff

    # ACT
    notFlattened = second._correct_wavelengths(scene.copy(), "VIS")

    # ASSERT
    assert isinstance(extractor.flatPassHandoff, FlatPassHandoff)
    pd.testing.assert_series_equal(notFlattened["wavelengthMean"], flattened["wavelengthMean"])
    assert np.all(_moved_nm(scene, notFlattened, 4) != 0)


@pytest.mark.parametrize("settings", [{TUNING_SETTING: False}, {}])
def test_extraction_with_no_qc_table_still_applies_the_model(log, tmp_path, settings) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings=settings, arc=_header(ARC_DEG))
    if not settings:
        extractor = _attach(extractor)
    extractor.qc = False
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    assert extractor.qc is False
    assert np.all(_moved_nm(scene, tuned, 4) != 0)


def test_an_unreadable_dispersion_map_leaves_a_skipped_frame_unshifted(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings={TUNING_SETTING: False})
    extractor.dispersionMap = str(tmp_path / "missing.fits")
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    pd.testing.assert_frame_equal(tuned, scene)
    assert extractor.skyShiftsNm is None


@pytest.mark.parametrize("attached", [True, False], ids=["attached arc", "switched off"])
def test_a_skipped_frame_leaves_the_input_table_unchanged(log, tmp_path, attached) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings=None if attached else {TUNING_SETTING: False}, arc=_header(ARC_DEG))
    extractor = _attach(extractor) if attached else extractor
    scene = build_sky_scene()
    before = scene.copy()

    # ACT
    tuned = extractor._tune_or_skip(scene, "VIS")

    # ASSERT
    pd.testing.assert_frame_equal(scene, before)
    assert np.all(_moved_nm(scene, tuned, 4) != 0)


@pytest.mark.parametrize("attached", [True, False], ids=["attached arc", "switched off"])
def test_the_log_line_of_a_skipped_frame_holds_for_both_reasons(log, tmp_path, attached) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path, settings=None if attached else {TUNING_SETTING: False}, arc=_header(ARC_DEG))
    extractor = _attach(extractor) if attached else extractor

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    messages = [message for _, message in log.messages]
    assert "Skyline tuning skipped: the rotator-flexure model shifts the orders that have a curve" in messages


def _warned_about_the_arc_header(log) -> bool:
    return any("arc header could not be read" in message for level, message in log.messages if level == "warning")


@pytest.mark.parametrize("attached", [True, False], ids=["attached arc", "switched off"])
def test_an_unreadable_arc_header_gives_a_skipped_frame_no_shift(log, tmp_path, attached) -> None:
    # ARRANGE: THE MAP'S TABLE CAN BE READ, ITS HEADER CANNOT, SO THE ARC'S ANGLE IS UNKNOWN AND NOT A DAYTIME ONE
    extractor = _vis(log, tmp_path, settings=None if attached else {TUNING_SETTING: False})
    extractor = _attach(extractor) if attached else extractor
    extractor._dispersion_map_header = lambda: None
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    pd.testing.assert_frame_equal(tuned, scene)
    assert extractor.skyShiftsNm is None
    assert "SKY FLEX PRED PX" not in _names(extractor)
    assert _warned_about_the_arc_header(log)


def test_an_unreadable_arc_header_gives_a_refused_order_no_shift(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis(log, tmp_path)
    extractor._dispersion_map_header = lambda: None
    scene = build_sky_scene(iHeight=0.0)

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    _assert_unshifted(extractor, scene, tuned, 4)
    assert _warned_about_the_arc_header(log)


def test_an_unreadable_arc_header_gives_the_nir_fit_no_seed(log, tmp_path, monkeypatch) -> None:
    # ARRANGE
    seeds = _seed_spy(monkeypatch)
    extractor = _nir(log, tmp_path)
    extractor._dispersion_map_header = lambda: None

    # ACT
    extractor._tune_or_skip(build_nir_orders(linesOnly=[]), "NIR")

    # ASSERT
    assert seeds == [None]
    assert _warned_about_the_arc_header(log)


def test_nir_frame_with_no_sky_lines_takes_the_model_in_every_order(log, tmp_path) -> None:
    # ARRANGE: NO ORDER HAS A LINE, SO THE GLOBAL FIT FALLS BACK AND EVERY ORDER IS REFUSED
    extractor = _nir(log, tmp_path)
    scene = build_nir_orders(linesOnly=[])

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "NIR")

    # ASSERT
    assert _value(extractor, "SKY TUNING") == "skylines-per-order"
    for order in NIR_ORDERS:
        _assert_shift(extractor, scene, tuned, order, NIR_PX, NIR_RMS_PX * abs(NIR_DISPERSION))


def test_nir_order_without_a_global_correction_takes_the_model(log, tmp_path) -> None:
    # ARRANGE: ORDER 14 HAS NO USABLE PIXEL SCALE, SO IT HAS NO GEOMETRY AND THE GLOBAL FIT LEAVES IT OUT
    extractor = _nir(log, tmp_path)
    scene = build_nir_orders()
    scene.loc[scene["order"] == 14, "pixelScaleNm"] = np.nan

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "NIR")

    # ASSERT
    assert _value(extractor, "SKY TUNING") == "skylines-global"
    _assert_shift(extractor, scene, tuned, 14, NIR_PX, NIR_RMS_PX * abs(NIR_DISPERSION))
    assert extractor.skyCorrections[14].source == SOURCE_FLEXURE
    assert extractor.skyShiftSources[14] == "model"
    # THE OTHER ORDERS KEEP THE FIT'S OWN SHIFT, NEAR -3 px, AND THE RESIDUAL COUNTS ONLY THEM
    assert _value(extractor, "SKY SHIFT O15 PX") == pytest.approx(-3.06, abs=0.15)
    assert _value(extractor, "SKY FLEX RESID PX") == pytest.approx(-3.0 - NIR_PX, abs=0.2)


def test_nir_order_without_a_global_correction_stays_unshifted_with_no_absrot(log, tmp_path) -> None:
    # ARRANGE
    extractor = _nir(log, tmp_path, science=_header(None))
    scene = build_nir_orders()
    scene.loc[scene["order"] == 14, "pixelScaleNm"] = np.nan

    # ACT
    tuned = extractor._tune_or_skip(scene.copy(), "NIR")

    # ASSERT
    _assert_unshifted(extractor, scene, tuned, 14)
    assert 14 not in extractor.skyCorrections


def _seed_spy(monkeypatch: pytest.MonkeyPatch) -> list:
    from soxspipe.commonutils import nir_sky_velocity

    seeds = []
    real = nir_sky_velocity.fit_nir_sky_corrections

    def spy(orderLines, geometry, seedPx, *args, **kwargs):
        seeds.append(seedPx)
        return real(orderLines, geometry, seedPx, *args, **kwargs)

    monkeypatch.setattr(nir_sky_velocity, "fit_nir_sky_corrections", spy)
    return seeds


def test_nir_fit_is_seeded_by_the_model_when_no_order_gives_a_seed(log, tmp_path, monkeypatch) -> None:
    # ARRANGE
    seeds = _seed_spy(monkeypatch)
    monkeypatch.setattr("soxspipe.commonutils.nir_sky_refit.global_seed_px", lambda *args: None)
    extractor = _nir(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert seeds == [pytest.approx(NIR_PX, abs=1e-3)]
    assert any("seed" in message and "flexure" in message for level, message in log.messages if level == "info")


def test_nir_fit_keeps_the_seed_the_sky_lines_gave(log, tmp_path, monkeypatch) -> None:
    # ARRANGE
    seeds = _seed_spy(monkeypatch)
    extractor = _nir(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert seeds == [pytest.approx(-3.0, abs=0.5)]


def test_nir_fit_has_no_seed_when_the_model_cannot_give_one(log, tmp_path, monkeypatch) -> None:
    # ARRANGE
    seeds = _seed_spy(monkeypatch)
    extractor = _nir(log, tmp_path, science=_header(None))

    # ACT
    extractor._tune_or_skip(build_nir_orders(linesOnly=[]), "NIR")

    # ASSERT
    assert seeds == [None]


def test_xshooter_like_arm_with_no_model_is_unchanged_when_tuning_is_off(log, tmp_path) -> None:
    # ARRANGE
    parameters = {key: value for key, value in vis_parameters().items() if key != "rotator-flexure-model"}
    extractor = _vis(log, tmp_path, settings={TUNING_SETTING: False}, detectorParams=parameters)
    scene = build_sky_scene()

    # ACT
    tuned = extractor._tune_or_skip(scene, "VIS")

    # ASSERT
    assert tuned is scene
    assert extractor.skyShiftsNm is None
    assert "SKY SHIFT O4" not in _names(extractor)
