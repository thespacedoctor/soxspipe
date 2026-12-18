"""A nod or an offset with no object trace anywhere writes a combined robust boxcar spectrum (DY-2746).

The harness of ``test_nod_b_only_2d_spectrum`` runs the stacked pass with the real difference frames, the real
rectification and the real product writers. The stand-in extractor finds no trace. Its boxcar is the real one:
``image_transformer`` and ``extract_single_order`` on the synthetic map, at the slit position the recipe asks for.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits

from soxspipe.commonutils.horne_extraction import extract_single_order
from soxspipe.commonutils.slit_alignment import build_two_d_map_images
from soxspipe.commonutils.toolkit import append_qc
from soxspipe.recipes import soxs_offset
from soxspipe.recipes.extraction_stacking import NO_TRACE_STANDARD_MESSAGE
from soxspipe.recipes.nod_2d_pair import NO_SHIFT_MESSAGE, NodPairAlignment
from soxspipe.recipes.nod_object_check import no_trace_message
from tests.factories import grid_point_nm
from tests.integration.test_nod_b_only_2d_spectrum import JOINS, NAMES, PROVENANCE, SHAPE, _nod, _provenance, _warnings
from tests.unit._full_slit_scene import ARCSEC_PER_PIXEL, ORDER_COLUMNS, TRACE_ROW, build_transformer

pytestmark = pytest.mark.integration

OFFSET_KEYWORD = "ESO SEQ CUMOFF Y"
# THE COMMANDED OFFSETS (ARCSEC). THE OBJECT SITS AT MINUS THE OFFSET, 8 ROWS BELOW THE SLIT CENTRE AT A, 8 ABOVE AT B
OFFSETS = {"A": 4.0, "B": -4.0}
NOISE_COUNTS = 1.0
# THE PEAK OF THE OBJECT IN ONE PIXEL IS NEAR THE NOISE, TOO FAINT TO TRACE
PEAK_COUNTS = 1.2
PROFILE_SIGMA_ROWS = 1.0
OBJECT_COUNTS = PEAK_COUNTS * PROFILE_SIGMA_ROWS * np.sqrt(2 * np.pi)
APERTURE_HALF_ROWS = 3


class _Frame(str):
    """A raw frame of the harness, which names a frame by its nod position, with an offset header."""

    header: dict[str, float]

    def __new__(cls, position: str, offset: float | None = None) -> _Frame:
        frame = super().__new__(cls, position)
        frame.header = {OFFSET_KEYWORD: OFFSETS[position] if offset is None else offset, "MJD-OBS": 60000.0}
        return frame


def _faint_objects(arcsec: dict[str, float]) -> dict[str, np.ndarray]:
    """Return a noise image with a faint object at the slit position ``arcsec`` gives for each nod position."""
    rng = np.random.default_rng(2746)
    rows = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]][0]
    return {
        position: rng.normal(0.0, NOISE_COUNTS, SHAPE)
        + PEAK_COUNTS * np.exp(-0.5 * ((rows - TRACE_ROW - slit / ARCSEC_PER_PIXEL[10]) / PROFILE_SIGMA_ROWS) ** 2)
        for position, slit in arcsec.items()
    }


def _boxcar_spectrum(log: Any, frame: Any, centreArcsec: float) -> pd.DataFrame:
    """Extract order 10 of ``frame`` with the real robust boxcar, centred on ``centreArcsec``."""
    transformer = build_transformer(log, fixedSlitCentreArcsec=centreArcsec, slitHalfLength=APERTURE_HALF_ROWS)
    rows, columns = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]].astype(float)
    noFlags = np.zeros(SHAPE, dtype=bool)
    transformer.cache_image("fluxRaw", np.asarray(frame.data), associatedMask=noFlags)
    transformer.cache_image("variance", np.ones(SHAPE), associatedMask=noFlags)
    for name, image in {
        "wavelength": 500.0 + 0.1 * columns,
        "slit": ARCSEC_PER_PIXEL[10] * (rows - TRACE_ROW),
        "sliceError": np.ones(SHAPE),
        "fluxSky": np.zeros(SHAPE),
    }.items():
        transformer.cache_image(name, image)
    order = extract_single_order(
        [transformer.get_order_slices()[0], transformer.get_order_rectified()[0]],
        log,
        slitHalfLength=APERTURE_HALF_ROWS,
        clippingSigma=3,
        clippingIterationLimit=2,
        axisA="x",
        axisB="y",
        boxcarOnly=True,
    ).extractions
    return pd.DataFrame(
        {
            "WAVE": [grid_point_nm(wavelength) * u.nm for wavelength in order["wavelengthMean"]],
            "FLUX_COUNTS": order["extractedFluxBoxcarRobust"].to_numpy(dtype=float),
            "ERR_COUNTS": np.sqrt(order["varianceSpectrum"].to_numpy(dtype=float)),
            "FLUX_DENSITY_COUNTS": order["extractedFluxBoxcarRobust"].to_numpy(dtype=float),
        }
    )


def _untraced_recipe(
    log: Any,
    tmpPath: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    arcsec: dict[str, float] | None = None,
) -> tuple[Any, list[dict[str, Any]]]:
    """Return a recipe whose frames hold no traceable object, and the arguments of each extraction it makes."""
    slitPositions = arcsec or {position: -offset for position, offset in OFFSETS.items()}
    recipe = _nod(log, tmpPath, monkeypatch, "", recipeName, objects=_faint_objects(slitPositions))
    if "offset" in recipeName:
        recipe.__class__ = soxs_offset
    commonutils = import_module("soxspipe.commonutils")
    calls: list[dict[str, Any]] = []

    class BoxcarExtractor(commonutils.horne_extraction):
        def __init__(self, **kwargs: Any) -> None:
            super().__init__(**kwargs)
            calls.append(kwargs)
            self.centre = kwargs.get("noTraceCentreArcsec") if kwargs.get("noTraceFallback") else None
            self.frame = kwargs["skySubtractedFrame"]
            # THE SEARCH MEASURED A FRACTION BEFORE IT GAVE UP. THE BOXCAR EXTRACTION DOES NOT SEARCH
            self.detectedFraction = 0.05 if self.centre is None else None
            if self.centre is not None:
                self.orderPixelTable = pd.DataFrame({"order": [10, 11]})

        def extract(self) -> tuple[Any, Any, Any, Any, Any]:
            if self.centre is None:
                return _with_qc(recipe, "SAMPLES DET FRAC", 0.05), recipe.products, None, None, None
            qcTable = _with_qc(recipe, "EXTRACT METHOD", "boxcar")
            return (
                qcTable,
                recipe.products,
                _boxcar_spectrum(log, self.frame, self.centre),
                JOINS["B"],
                "extracted.fits",
            )

    monkeypatch.setattr(commonutils, "horne_extraction", BoxcarExtractor)
    return recipe, calls


def _with_qc(recipe: Any, name: str, value: Any) -> pd.DataFrame:
    return append_qc(
        recipe.qc,
        recipeName=recipe.recipeName,
        qcName=name,
        qcValue=value,
        qcComment=name,
        obsDateUtc="2026-01-17T00:00:00",
        reductionDateUtc="2026-01-18T00:00:00",
        qcUnit=None,
        toHeader=True,
    )


def _reduce(recipe: Any, frameShifts: Any = ((), ())) -> Any:
    """Run the stacked pass and the last product writes, in the order ``produce_product`` makes them."""
    framesA, framesB = [_Frame("A"), _Frame("A")], [_Frame("B"), _Frame("B")]
    if isinstance(recipe, soxs_offset):
        stacked = recipe._reduce_stacked_offset_pair(framesA, framesB, "orders.fits", False)
    else:
        rows, columns = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]].astype(float)
        mapImages = build_two_d_map_images(
            500.0 + 0.1 * columns, ARCSEC_PER_PIXEL[10] * (rows - TRACE_ROW), np.full(SHAPE, 10.0)
        )
        stacked = recipe._reduce_stacked_ab_pair(
            framesA,
            framesB,
            "orders.fits",
            False,
            frameNames=NAMES,
            pairAlignment=NodPairAlignment(None, mapImages, 8.0, frameShifts),
        )
    recipe._write_rectified_2d_products(stacked.rectified)
    recipe._report_unwritten_2d()
    return stacked


def _qc(recipe: Any, name: str) -> list[Any]:
    return recipe.qc.loc[recipe.qc["qc_name"] == name, "qc_value"].tolist()


def test_a_science_nod_with_no_trace_writes_the_1d_and_2d_spectra_of_both_positions_and_does_not_fail(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")

    # ACT
    stacked = _reduce(recipe)

    # ASSERT: BOTH SPECTRA HOLD THE FRAMES OF BOTH POSITIONS
    frames = [*PROVENANCE["A"], *PROVENANCE["B"]]
    assert _provenance(tmp_path / "SYNTHETIC_SPECTRUM.fits") == frames
    assert _provenance(tmp_path / "SYNTHETIC_2D.fits") == frames
    assert stacked.forceFailure is False
    assert recipe.unwrittenProducts == ()
    assert _warnings(log).count(no_trace_message(isOffset=False)) == 1
    assert NO_SHIFT_MESSAGE not in _warnings(log)
    assert _qc(recipe, "OBJECT DETECTED") == [0]
    assert _qc(recipe, "N FRAMES NO OBJECT") == [4]
    assert set(_qc(recipe, "EXTRACT METHOD")) == {"boxcar"}
    assert recipe.isBoxcarSpectrum is True
    # THE TRACE IS LOOKED FOR FIRST, AND ONLY THE SECOND PASS ASKS FOR A BOXCAR
    assert [call.get("noTraceCentreArcsec") for call in calls] == [None, None, -4.0, 4.0]


def test_the_header_of_a_boxcar_spectrum_says_that_no_object_was_detected(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")

    # ACT
    _reduce(recipe)

    # ASSERT
    header = fits.getheader(tmp_path / "SYNTHETIC_SPECTRUM.fits")
    assert header["ESO QC OBJECT DETECTED"] == 0
    assert header["ESO QC EXTRACT METHOD"] == "boxcar"


def test_the_combined_boxcar_recovers_the_flux_of_an_object_too_faint_to_trace(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")

    # ACT
    stacked = _reduce(recipe)

    # ASSERT: THE NOISE OF THE MEAN OVER THE ORDER IS ABOUT 0.5 COUNTS
    flux = np.asarray(stacked.stackedSpectrum["FLUX_COUNTS"], dtype=float)
    noise = NOISE_COUNTS * np.sqrt(2 * APERTURE_HALF_ROWS + 1) / np.sqrt(ORDER_COLUMNS)
    assert noise < OBJECT_COUNTS / 5
    assert np.nanmean(flux) == pytest.approx(OBJECT_COUNTS, abs=3 * noise)


def test_the_2d_spectrum_of_a_boxcar_nod_shows_the_object_once_and_takes_no_slit_correction(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A BRIGHT OBJECT, SO THAT IT CAN BE SEEN. THE STAND-IN STILL FINDS NO TRACE
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")
    rows = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]][0]
    stack = recipe.clip_and_stack_with_counts

    def stack_with_object(frames: Any, **kwargs: Any) -> Any:
        counted = stack(frames=frames, **kwargs)
        counted.stack.data = counted.stack.data + 400.0 * (rows == (10 if frames[0] == "A" else 26))
        return counted

    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", stack_with_object)

    # ACT
    _reduce(recipe)

    # ASSERT: ONE PEAK, AT THE A POSITION, SO THE B-A FRAME WAS SHIFTED BY THE COMMANDED THROW
    path = tmp_path / "SYNTHETIC_2D.fits"
    flux = np.where(fits.getdata(path, "QUAL") == 0, fits.getdata(path, "FLUX").astype(float), np.nan)[:, :10]
    profile = np.nan_to_num(np.nanmedian(flux, axis=1))
    header = fits.getheader(path, "FLUX")
    peakArcsec = header["CRVAL2"] + header["CDELT2"] * (np.argmax(profile) + 1 - header["CRPIX2"])
    assert peakArcsec == pytest.approx(-4.0, abs=header["CDELT2"])
    assert profile.max() > 100
    assert _qc(recipe, "ORD10 2D SLIT SRC") == ["none"]


def test_a_science_offset_with_no_trace_extracts_the_slit_centre_and_does_not_fail(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-offset", {"A": 0.0, "B": 5.0})

    # ACT
    stacked = _reduce(recipe)

    # ASSERT
    assert (tmp_path / "SYNTHETIC_SPECTRUM.fits").is_file()
    assert (tmp_path / "SYNTHETIC_2D.fits").is_file()
    assert stacked.forceFailure is False
    assert _warnings(log).count(no_trace_message(isOffset=True)) == 1
    assert _qc(recipe, "OBJECT DETECTED") == [0]
    assert _qc(recipe, "N FRAMES NO OBJECT") == [2]
    assert _qc(recipe, "EXTRACT METHOD") == ["boxcar"]
    assert [call.get("noTraceCentreArcsec") for call in calls] == [None, 0.0]


@pytest.mark.parametrize("recipeName", ["soxs-nod-std", "soxs-offset-std"])
def test_a_standard_with_no_trace_writes_the_boxcar_builds_no_response_and_fails(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeName: str
) -> None:
    # ARRANGE
    recipe, calls = _untraced_recipe(log, tmp_path, monkeypatch, recipeName)
    recipe.generateReponseCurve = True
    responses: list[Any] = []
    monkeypatch.setattr(
        import_module("soxspipe.commonutils"), "response_function", lambda **kwargs: responses.append(kwargs)
    )

    # ACT
    stacked = _reduce(recipe)

    # ASSERT
    assert stacked.forceFailure == NO_TRACE_STANDARD_MESSAGE
    assert responses == []
    assert not any(call["notFlattened"] for call in calls)
    assert (tmp_path / "SYNTHETIC_SPECTRUM.fits").is_file()
    assert not (tmp_path / "SYNTHETIC_2D.fits").exists()
    assert recipe.unwrittenProducts == ()
    assert _qc(recipe, "OBJECT DETECTED") == [0]
    assert f"ERROR: {NO_TRACE_STANDARD_MESSAGE}" in recipe.extractionNotes


def test_the_boxcar_pass_keeps_the_qcs_of_the_trace_search_and_drops_the_rest_of_the_first_pass(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")
    recipe.qc = _with_qc(recipe, "EARLIER", 1)
    state = recipe._pass_state()
    recipe.qc = _with_qc(recipe, "SAMPLES DET FRAC", 0.05)
    recipe.qc = _with_qc(recipe, "INNER ORDER PIX MEAN", 3.0)

    # ACT
    recipe._restore_pass_state(state)

    # ASSERT
    assert recipe.qc["qc_name"].tolist() == ["EARLIER", "SAMPLES DET FRAC"]


def test_a_combined_frame_with_no_trace_is_extracted_again_as_two_positions_and_the_qc_says_so(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE ALIGNMENT PLANNED ONE EXTRACTION OF THE COMBINED FRAME
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")
    recipe._record_nod_combination(SimpleNamespace(fallbackCount=0, orderShifts={10: 8.0}), "2026-01-17T00:00:00")
    cycles: list[dict[str, Any]] = []
    realCycle = recipe.process_single_ab_nodding_cycle

    def process(**kwargs: Any) -> Any:
        cycles.append(kwargs)
        return (None, False, None) if kwargs.get("shiftAndAdd") else realCycle(**kwargs)

    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", process)
    monkeypatch.setattr(
        import_module("soxspipe.recipes.soxs_nod"), "combine_shifted_counts", lambda counts, *_: counts, raising=False
    )

    # ACT
    recipe._reduce_stacked_ab_pair(
        [_Frame("A"), _Frame("A")],
        [_Frame("B"), _Frame("B")],
        "orders.fits",
        False,
        shiftAndAdd=SimpleNamespace(orderShifts={10: 8.0}, mapImages=None),
        frameNames=NAMES,
    )

    # ASSERT
    assert len(cycles) == 2
    assert cycles[1]["boxcarCentres"] == {"A": -4.0, "B": 4.0}
    assert _qc(recipe, "NOD COMBINED") == [0]
    assert _qc(recipe, "N FRAMES NO OBJECT") == [4]


def test_the_aperture_follows_the_shift_that_the_slit_alignment_gave_the_frames(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _untraced_recipe(log, tmp_path, monkeypatch, "soxs-nod")

    # ACT: THE SECOND A FRAME WAS MOVED 1 ARCSEC UP THE SLIT
    _reduce(recipe, (({10: 0.0}, {10: -1.0}), ({10: 0.0}, {10: 0.0})))

    # ASSERT
    assert [call.get("noTraceCentreArcsec") for call in calls][2:] == [-3.5, 4.0]


@pytest.mark.parametrize(("recipeName", "isOffset"), [("soxs-nod", False), ("soxs-offset", True)])
def test_the_log_of_a_boxcar_2d_spectrum_names_the_missing_trace_once_and_no_check_or_borrowed_offset(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeName: str, isOffset: bool
) -> None:
    # ARRANGE
    recipe, _ = _untraced_recipe(log, tmp_path, monkeypatch, recipeName)

    # ACT
    _reduce(recipe)

    # ASSERT: THE 2D SPECTRUM IS WRITTEN WITH NO ORDER SHIFTED
    assert (tmp_path / "SYNTHETIC_2D.fits").is_file()
    assert _qc(recipe, "ORD10 2D SLIT SRC") == ["none"]
    # ONE WARNING ABOUT THE TRACE, AND ONE RECIPE LOG LINE THAT SAYS WHAT IT MEANS FOR THE 2D SPECTRUM
    assert [text for text in _warnings(log) if "trace" in text] == [no_trace_message(isOffset)]
    messages = [str(text) for _, text in log.messages]
    assert sum("There is no object trace to line up the orders" in text for text in messages) == 1
    for misleading in ("was skipped", "too faint to line up", "too scattered", "nearest order", "is not known"):
        assert not any(misleading in text for text in messages)
