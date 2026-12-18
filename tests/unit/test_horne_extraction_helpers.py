"""Analytic contracts for Horne-extraction helper calculations."""

from __future__ import annotations

import importlib
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.detect_continuum import NoObjectTraceError
from soxspipe.commonutils.extraction_notes import extraction_note_logger
from soxspipe.commonutils.horne_extraction import (
    EXTRACTION_ERROR_LABEL,
    FlatPassHandoff,
    OrderExtraction,
    _slit_edge_truncated_columns,
    _sort_and_clean_extractions,
    _unsupported_pixel_mask,
    compute_boxcar_extractions,
    compute_extractions,
    extract_single_order,
    fit_object_profile,
    generate_masks,
    horne_extraction,
    profile_clip_cap_rows,
)
from soxspipe.commonutils.image_transformer import FLAGGED_PIXEL_AREA_FRACTION
from soxspipe.commonutils.phase3 import PER_ARM_MODE
from tests.factories import instrument_header, product_table, qc_table, soxs_merge_extractor
from tests.factories.disp_tab import disp_tab_with_qcs
from tests.factories.flux_calibration import calibrate_spectrum
from tests.factories.transformer_stubs import ClipRejectMappingStub
from tests.unit._plot_spies import draw_instead_of_saving, probe_on_savefig, spy_figures

horneModule = importlib.import_module("soxspipe.commonutils.horne_extraction")

pytestmark = pytest.mark.unit

# A FLAT RESPONSE THAT COVERS THE SYNTHETIC NIR ORDERS OF THE EMPTY-ORDER TEST
RESPONSE_WAVES = [900.0, 1100.0]


def _extractor(log: object) -> horne_extraction:
    """A bare extractor. It is an X-Shooter one, so the order merge tests here pin the linear grid and ``np.interp``
    that X-Shooter keeps; the SOXS log-wavelength merge is tested in ``test_merge_on_log_grid`` (DY-2348)."""
    extractor = object.__new__(horne_extraction)
    extractor.log = log
    extractor.inst = "xsh"
    extractor.notFlattened = ""
    extractor.recipeSettings = {}
    return extractor


def _configure_synthetic_orchestration(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    products: bool | pd.DataFrame,
) -> tuple[horne_extraction, pd.DataFrame, dict[str, object]]:
    """Build an extractor with deterministic collaborators for public orchestration tests."""
    import fundamentals

    import soxspipe.commonutils.toolkit as toolkit

    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    frame = CCDData(
        np.full((2, 3), 10.0),
        unit=u.electron,
        meta=instrument_header(),
        mask=np.zeros((2, 3), dtype=bool),
        uncertainty=StdDevUncertainty(np.ones((2, 3)), unit=u.electron),
    )
    orderSlice = pd.DataFrame({"order": [10, 10]})
    extraction = pd.DataFrame(
        {
            "order": [10, 10, 10],
            "wavelengthMean": [500.0, 501.0, 502.0],
            "pixelScaleNm": [0.1, 4.0, 0.1],
            "extractedFluxOptimal": [1.0, 2.0, 3.0],
            "slitEdgeTruncated": [False, False, False],
        }
    )
    merged = pd.DataFrame(
        {
            "WAVE": [500.0, 502.0],
            "FLUX_COUNTS": [1.0, 3.0],
            "SNR": [1.5, 2.5],
            "FLUX_DENSITY_COUNTS": [0.1, 0.3],
        }
    )
    captured: dict[str, object] = {}

    class FakeTransformer(ClipRejectMappingStub):
        """Minimal rectification collaborator with deterministic order slices."""

        def __init__(self, **kwargs: object) -> None:
            captured["transformer"] = kwargs
            captured["transformerInstance"] = self

        def cache_image(self, name: str, image: np.ndarray, **kwargs: object) -> None:
            captured.setdefault("cached", []).append(name)
            captured.setdefault("cacheKwargs", {})[name] = kwargs

        def get_order_slices(self) -> list[pd.DataFrame]:
            return [orderSlice]

        def get_order_wavelength_ranges(self) -> list[tuple[float, float]]:
            return [(499.0, 503.0)]

        def get_order_rectified(self) -> list[dict[str, np.ndarray]]:
            return [{}]

    extractor = _extractor(log)
    extractor.orderPixelTable = pd.DataFrame({"order": [10]})
    extractor.qc = pd.DataFrame()
    extractor.products = products
    extractor.kw = lambda key: key
    extractor.arm = "VIS"
    extractor.inst = "soxs"
    extractor.twoDMap = {
        "WAVELENGTH": CCDData(np.ones((2, 3)), unit=u.nm),
        "SLIT": CCDData(np.zeros((2, 3)), unit=u.one),
    }
    extractor.skySubtractedFrame = frame
    extractor.subtractedFrame = None
    extractor.settings = {"instrument": "soxs"}
    extractor.twoDMapPath = "two-d-map.fits"
    extractor.dispersionMap = "dispersion-map.fits"
    extractor.slitHalfLength = 2
    extractor.debug = False
    extractor.turnOffMP = True
    extractor.clippingSigma = 3.0
    extractor.clippingIterationLimit = 2
    extractor.axisA = "x"
    extractor.axisB = "y"
    # THE TELLURIC-LINE SHIFT QC HAS ITS OWN TESTS (test_horne_telluric_shift.py); THIS SCENE PINS THE ORCHESTRATION
    extractor.recipeSettings = {"horne-extraction-profile-poly-order": 2, "measure-telluric-shift": False}
    extractor.recipeName = "soxs-stare"
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.notFlattened = ""
    monkeypatch.setattr(transformerModule, "image_transformer", FakeTransformer)
    monkeypatch.setattr(
        fundamentals,
        "fmultiprocess",
        lambda **kwargs: captured.update(multiprocessKwargs=kwargs) or [OrderExtraction(extraction, None)],
    )
    monkeypatch.setattr(
        toolkit,
        "add_snr_efficiency_qcs",
        lambda **kwargs: captured.update(snrKwargs=kwargs) or kwargs["qcTable"],
    )
    extractor.plot_extracted_spectrum_qc = lambda **kwargs: captured.update(kwargs)
    extractor.plot_slit_drift_qc = lambda transformer: captured.update(slitDriftTransformer=transformer)
    extractor.tune_wavelength_calibration_to_skylines = lambda orders, arm: orders
    extractor.merge_extracted_orders = lambda orders: (merged.copy(), {"10-11": 501.0})
    # A FLAT-PASS HAND-OFF WITH NO SKY SHIFTS AND NO TRACE, AS A NOT-FLATTENED EXTRACTION NEEDS ONE
    extractor.flatPass = FlatPassHandoff(skyShiftsNm=None, objectTracePath=None)
    return extractor, extraction, captured


def test_order_array_extraction_coerces_numeric_values_and_missing_object_flux(
    log: object,
) -> None:
    extractor = _extractor(log)
    order = pd.DataFrame(
        {
            "wavelength_shifted": [500.0, "invalid"],
            "skyFlux": [4.0, "invalid"],
        }
    )

    wavelength, sky, objectFlux = extractor._extract_order_arrays(order)

    np.testing.assert_allclose(wavelength, [500.0, np.nan], equal_nan=True)
    np.testing.assert_allclose(sky, [4.0, np.nan], equal_nan=True)
    assert objectFlux.isna().all()


def test_extract_orchestrates_synthetic_orders_without_writing_products(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Extract synthetic order slices while leaving product writing disabled."""
    extractor, extraction, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)

    qc, products, mergedSpectrum, joins, filePath = extractor.extract()

    assert qc["qc_name"].tolist() == ["N ORDERS SLIT EDGE", "SKY TUNING"]
    assert qc.loc[0, "qc_value"] == 0
    assert qc.loc[1, "qc_value"] == "skylines"
    assert products is False
    assert filePath is False
    assert joins == {"10-11": 501.0}
    assert captured["snrKwargs"]["arm"] == "VIS"
    assert captured["snrKwargs"]["orderJoins"] == {"10-11": 501.0}
    assert mergedSpectrum["WAVE"].tolist() == [500.0, 502.0]
    assert captured["transformer"]
    assert captured["cached"] == ["fluxRaw", "variance"]
    assert captured["cacheKwargs"]["variance"]["associatedMask"] is extractor.skySubtractedFrame.mask
    assert captured["slitDriftTransformer"] is captured["transformerInstance"]
    assert captured["extractions"][0].equals(extraction.drop(columns=["slitEdgeTruncated"]))
    assert extractor.slitEdgeOrders == []


def _extract_method_rows(qc: pd.DataFrame) -> pd.DataFrame:
    if "qc_name" not in qc:
        return qc
    return qc.loc[qc["qc_name"] == "EXTRACT METHOD"]


def test_extract_in_fallback_records_the_boxcar_method_and_centres_every_order_on_the_slit(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.noTraceFallback = True
    extractor.traceFallback = True

    qc, *_ = extractor.extract()

    methodRows = _extract_method_rows(qc)
    assert methodRows["qc_value"].tolist() == ["boxcar"]
    assert methodRows["qc_unit"].tolist() == [None]
    assert methodRows["to_header"].tolist() == [True]
    assert qc["qc_name"].tolist() == ["EXTRACT METHOD", "N ORDERS SLIT EDGE", "SKY TUNING"]
    assert captured["transformer"]["fixedSlitCentreArcsec"] == 0.0
    assert captured["multiprocessKwargs"]["boxcarOnly"] is True


def test_extract_in_fallback_uses_the_given_slit_centre_and_skips_the_slit_drift_plot(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.noTraceFallback = True
    extractor.traceFallback = True
    extractor.noTraceCentreArcsec = 2.5

    extractor.extract()

    assert captured["transformer"]["fixedSlitCentreArcsec"] == 2.5
    assert "slitDriftTransformer" not in captured


def test_extract_with_a_trace_records_the_optimal_method_and_uses_the_fitted_trace(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.noTraceFallback = True

    qc, *_ = extractor.extract()

    assert _extract_method_rows(qc)["qc_value"].tolist() == ["optimal"]
    assert captured["transformer"]["fixedSlitCentreArcsec"] is None
    assert captured["multiprocessKwargs"]["boxcarOnly"] is False
    assert captured["slitDriftTransformer"] is captured["transformerInstance"]


@pytest.mark.parametrize(
    ("recipeName", "notFlattened"),
    [("soxs-nod", ""), ("soxs-offset", ""), ("soxs-stare", "_NOTFLAT")],
    ids=["nod", "offset", "unflattened-re-extraction"],
)
def test_extract_without_the_fallback_option_or_for_the_unflattened_rerun_records_no_method_qc(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    notFlattened: str,
) -> None:
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.recipeName = recipeName
    extractor.notFlattened = notFlattened
    extractor.noTraceFallback = notFlattened != ""

    qc, *_ = extractor.extract()

    assert _extract_method_rows(qc).empty


def test_the_not_flattened_extract_applies_the_flat_pass_shifts_and_tunes_nothing(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: extract() routes the not-flattened pass to the flat pass's shifts, never to skyline tuning."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.notFlattened = "_NOTFLAT"
    extractor.flatPass = FlatPassHandoff(skyShiftsNm={10: 0.25}, objectTracePath=None)
    merged: list[pd.DataFrame] = []
    realMerge = extractor.merge_extracted_orders

    def forbidden(*args: object, **kwargs: object) -> None:
        raise AssertionError("the not-flattened pass must not tune or test the arc")

    extractor.tune_wavelength_calibration_to_skylines = forbidden
    extractor._arc_attachment = forbidden
    extractor.merge_extracted_orders = lambda orders: merged.append(orders.copy()) or realMerge(orders)

    # ACT
    qc, *_ = extractor.extract()

    # ASSERT: THE 4 nm/px ROW IS FILTERED OUT BEFORE THE SHIFT
    assert merged[0]["wavelengthMean"].tolist() == [500.25, 502.25]
    assert not [name for name in qc.get("qc_name", []) if name.startswith("SKY")]


def test_the_flattened_extract_hands_on_what_it_tuned(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: after extract(), the flattened pass's hand-off carries the shifts its tuning applied."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor._arc_attachment = lambda: None

    def tune(orders: pd.DataFrame, arm: str) -> pd.DataFrame:
        extractor.skyShiftsNm = {10: -0.125}
        return orders

    extractor.tune_wavelength_calibration_to_skylines = tune

    # ACT
    extractor.extract()

    # ASSERT
    assert extractor.flatPassHandoff == FlatPassHandoff(skyShiftsNm={10: -0.125}, objectTracePath=None)


def test_extract_returns_empty_results_when_no_order_trace_exists(log: object) -> None:
    """Return the compatibility tuple without collaborators when no trace was detected."""
    extractor = _extractor(log)
    extractor.orderPixelTable = None
    extractor.qc = pd.DataFrame({"qc_name": ["existing"]})
    extractor.products = product_table().iloc[0:0]

    result = extractor.extract()

    assert result[0].equals(extractor.qc)
    assert result[1].empty
    assert result[2:] == (None, None, None)


def _construct_extractor(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    *,
    headerOverrides: dict[str, object],
    recipeName: str,
    locationSetIndex: object,
    slitLength: float = 8,
    binning: int = 1,
    traceFound: bool = True,
    noTraceFallback: bool = False,
    notFlattened: bool = False,
    omitHeaderKeys: tuple[str, ...] = (),
    scienceHeaders: object = False,
    slitOffsetsArcsec: object = None,
    unflattenedLevel: float | None = None,
    extraRecipeSettings: dict[str, object] | None = None,
    constructorArguments: dict[str, object] | None = None,
) -> tuple[horne_extraction, dict[str, object]]:
    """Build an extractor through its real constructor, with synthetic trace detection.

    The sky-subtracted frame is all ones. ``unflattenedLevel`` gives the unflattened frame that constant value instead
    of passing the sky-subtracted frame as both.
    """
    import soxspipe.commonutils as commonutils
    import soxspipe.commonutils.toolkit as toolkit
    from soxspipe.commonutils.base_util import base_util

    header = instrument_header()
    header["INSTRUME"] = "SOXS"
    header["MJDOBS"] = 60311.0
    for keyword, value in headerOverrides.items():
        header[keyword] = value
    for keyword in omitHeaderKeys:
        del header[keyword]
    frame = CCDData(
        np.ones((3, 3)),
        unit=u.electron,
        meta=header,
        mask=np.zeros((3, 3), dtype=bool),
        uncertainty=StdDevUncertainty(np.ones((3, 3)), unit=u.electron),
    )
    unflattenedFrame = frame if unflattenedLevel is None else frame.copy()
    if unflattenedLevel is not None:
        unflattenedFrame.data[:] = unflattenedLevel
    orderPixels = pd.DataFrame(
        {
            "order": [10, 10],
            "xcoord_centre": [4.0, 5.0],
        }
    )
    captured: dict[str, object] = {}

    def initialize_base(
        self: horne_extraction,
        receivedLog: object,
        settings: dict[str, object],
        **_: object,
    ) -> None:
        self.log = receivedLog
        self.settings = settings
        self.dispersionMap = "dispersion-map.fits"
        self.binx = binning
        self.biny = binning
        self.detectorParams = {"dispersion-axis": "x"}
        self.imageMap = pd.DataFrame({"wavelength": [500.0, 0.0], "slit_position": [0.0, 0.0]})
        self.twoDMap = {"WAVELENGTH": CCDData(np.ones((3, 3)), unit=u.nm, meta={"MJDOBS": 60310.5})}
        self.kw = lambda name: name
        self.arm = "VIS"
        self.axisA = "x"
        self.orderNums = np.array([10, 11, 12])

    class TraceDetector:
        """Synthetic trace detector exposing the public result tuple."""

        detectedFraction = None

        def __init__(self, **kwargs: object) -> None:
            captured.update(kwargs)

        def get(self) -> tuple[str, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
            if not traceFound:
                return (None, pd.DataFrame({"qc_name": ["TRACE"]}), product_table().iloc[0:0], None, None, None)
            return (
                "products/TRACE.fits",
                pd.DataFrame({"qc_name": ["TRACE"]}),
                product_table().iloc[0:0],
                pd.DataFrame(),
                orderPixels.copy(),
                pd.DataFrame(),
            )

    monkeypatch.setattr(base_util, "__init__", initialize_base)
    monkeypatch.setattr(commonutils, "detect_continuum", TraceDetector)
    monkeypatch.setattr(
        toolkit,
        "utility_setup",
        lambda **_: ("products/qc", "products"),
    )
    monkeypatch.setattr(
        toolkit,
        "unpack_order_table",
        lambda **_: (pd.DataFrame(), orderPixels.copy(), pd.DataFrame()),
    )

    extractor = horne_extraction(
        log=log,
        settings={"instrument": "soxs"},
        recipeSettings={
            "horne-extraction-slit-length": slitLength,
            "horne-extraction-profile-clipping-sigma": 3.0,
            "horne-extraction-profile-clipping-iteration-count": 2,
            **(extraRecipeSettings or {}),
        },
        skySubtractedFrame=frame,
        unflattenedFrame=unflattenedFrame,
        twoDMapPath="two-d-map.fits",
        recipeName=recipeName,
        qcTable=pd.DataFrame(),
        productsTable=product_table().iloc[0:0],
        dispersionMap="dispersion-map.fits",
        sofName="SYNTHETIC",
        locationSetIndex=locationSetIndex,
        startNightDate="2024-01-02",
        turnOffMP=True,
        noTraceFallback=noTraceFallback,
        notFlattened=notFlattened,
        scienceHeaders=scienceHeaders,
        slitOffsetsArcsec=slitOffsetsArcsec,
        **(constructorArguments or {}),
    )

    return extractor, captured


def test_constructor_prepares_vis_extraction_after_trace_detection(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Initialize the public extractor with the trace and order-table contracts intact."""
    extractor, captured = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": 1.0},
        recipeName="soxs-stare",
        locationSetIndex=2,
    )

    assert extractor.noddingSequence == ""
    assert extractor.filenameTemplate == "SYNTHETIC.fits"
    assert extractor.slitHalfLength == 4
    assert extractor.orderPixelTable["order"].tolist() == [10, 10]
    assert extractor.imageMap["wavelength"].tolist() == [500.0]
    assert captured["recipeName"] == "soxs-stare"
    assert captured["locationSetIndex"] == 2


def test_constructor_reads_the_ndit_card_of_the_sky_subtracted_frame(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The sky-line S/N gate needs the frame's NDIT (DY-2323)."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"DET_NDIT": 4},
        recipeName="soxs-stare",
        locationSetIndex=None,
    )

    assert extractor.ndit == 4


def test_constructor_takes_ndit_as_one_when_the_frame_has_no_ndit_card(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=None,
    )

    assert extractor.ndit == 1


def test_constructor_keeps_the_read_noise_the_recipe_passes(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The sky-line S/N gate uses the recipe's resolved read noise (DY-2323)."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=None,
        constructorArguments={"readNoise": 5.5},
    )

    assert extractor.readNoise == 5.5


def test_constructor_has_no_recipe_read_noise_by_default(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log, monkeypatch, headerOverrides={}, recipeName="soxs-stare", locationSetIndex=None
    )

    assert extractor.readNoise is None


def _sky_line_order(wavelength: np.ndarray) -> pd.DataFrame:
    """An order with a flat sky of 16 e- and one 20 e- sky line at 510 nm."""
    sky = np.full_like(wavelength, 16.0) + 20.0 * np.exp(-0.5 * ((wavelength - 510.0) / 0.08) ** 2)
    return pd.DataFrame({"wavelengthMean": wavelength, "skyFlux": sky})


def test_order_sky_line_snrs_use_the_recipe_read_noise_when_it_is_given(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The gate reads the resolved read noise, not the detector default of the extractor's own lookup."""
    orderDF = _sky_line_order(np.arange(500.0, 520.0, 0.05))
    extractor = _extractor(log)
    extractor.detectorParams = {"ron": 3.0}
    extractor.readNoise = 6.0
    monkeypatch.setattr(extractor, "_get_local_skylines_for_order", lambda *_: (None, np.array([510.0])), raising=False)

    snrs = extractor._order_sky_line_snrs(orderDF, 10)

    # 20 / SQRT(16 + 6^2)
    assert snrs == pytest.approx([20.0 / np.sqrt(52.0)], rel=1e-6)


def test_order_sky_line_snrs_use_the_detector_default_read_noise_when_the_recipe_gives_none(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    orderDF = _sky_line_order(np.arange(500.0, 520.0, 0.05))
    extractor = _extractor(log)
    extractor.detectorParams = {"ron": 3.0}
    monkeypatch.setattr(extractor, "_get_local_skylines_for_order", lambda *_: (None, np.array([510.0])), raising=False)

    snrs = extractor._order_sky_line_snrs(orderDF, 10)

    # 20 / SQRT(16 + 3^2)
    assert snrs == pytest.approx([4.0], rel=1e-6)


@pytest.mark.parametrize("ndit", [1, 4])
def test_order_sky_line_snrs_follow_the_extractor_ndit(log: object, monkeypatch: pytest.MonkeyPatch, ndit: int) -> None:
    """The gate's sky-line S/N is the NDIT 1 value times sqrt(NDIT) (DY-2323)."""
    wavelength = np.arange(500.0, 520.0, 0.05)
    sky = np.full_like(wavelength, 16.0)
    sky += 20.0 * np.exp(-0.5 * ((wavelength - 510.0) / 0.08) ** 2)
    orderDF = pd.DataFrame({"wavelengthMean": wavelength, "skyFlux": sky})
    extractor = _extractor(log)
    extractor.detectorParams = {"ron": 3.0}
    extractor.ndit = ndit
    monkeypatch.setattr(extractor, "_get_local_skylines_for_order", lambda *_: (None, np.array([510.0])), raising=False)

    snrs = extractor._order_sky_line_snrs(orderDF, 10)

    assert snrs == pytest.approx([4.0 * np.sqrt(ndit)], rel=1e-6)


def test_constructor_hands_the_slit_offsets_to_trace_detection(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    offsets = {2: 0.3, 3: -0.1}

    # ACT
    extractor, captured = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        slitOffsetsArcsec=offsets,
    )

    # ASSERT
    assert captured["slitOffsetsArcsec"] == offsets
    assert extractor.slitOffsetsArcsec == offsets


def test_constructor_gives_trace_detection_no_slit_offsets_when_it_is_given_none(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ACT
    _, captured = _construct_extractor(log, monkeypatch, headerOverrides={}, recipeName="soxs-nod", locationSetIndex=1)

    # ASSERT
    assert captured["slitOffsetsArcsec"] is None


def test_constructor_keeps_the_science_block_headers_for_the_attached_arc_test(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    block = (fits.Header({"MJD-OBS": 61217.0}), fits.Header({"MJD-OBS": 61217.01}))

    # ACT
    extractor, _ = _construct_extractor(
        log, monkeypatch, headerOverrides={}, recipeName="soxs-nod", locationSetIndex=1, scienceHeaders=block
    )

    # ASSERT
    assert extractor.scienceHeaders == list(block)


def test_constructor_measures_the_attached_arc_from_the_extracted_frame_without_a_science_block(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ACT
    extractor, _ = _construct_extractor(
        log, monkeypatch, headerOverrides={}, recipeName="soxs-stare", locationSetIndex=1
    )

    # ASSERT
    assert extractor.scienceHeaders == [extractor.skySubtractedFrame.header]


def test_constructor_raises_when_a_not_flattened_extraction_has_no_flat_pass_hand_off(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ACT AND ASSERT
    with pytest.raises(ValueError, match="flat pass hand-off"):
        _construct_extractor(
            log,
            monkeypatch,
            headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": 1.0},
            recipeName="soxs-nod",
            locationSetIndex=1,
            notFlattened=True,
        )


def test_constructor_detects_no_trace_for_a_not_flattened_extraction_with_a_hand_off(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    handoff = FlatPassHandoff(skyShiftsNm=None, objectTracePath="products/TRACE.fits")

    # ACT
    _, captured = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": 1.0},
        recipeName="soxs-nod",
        locationSetIndex=1,
        notFlattened=True,
        constructorArguments={"flatPass": handoff},
    )

    # ASSERT
    assert captured == {}


@pytest.mark.parametrize("notFlattened", [False, True])
def test_constructor_extracts_from_the_sky_subtracted_frame_the_caller_passes(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    notFlattened: bool,
) -> None:
    """The not-flattened pass reads the frame passed as ``skySubtractedFrame``, not the unflattened frame (DY-1976)."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        notFlattened=notFlattened,
        unflattenedLevel=5.0,
        constructorArguments={"flatPass": FlatPassHandoff(skyShiftsNm=None, objectTracePath="products/TRACE.fits")},
    )

    np.testing.assert_array_equal(extractor.skySubtractedFrame.data, np.ones((3, 3)))
    np.testing.assert_array_equal(extractor.unflattenedFrame.data, np.full((3, 3), 5.0))


def test_constructor_ignores_the_removed_global_clipping_sigma_key_in_a_workspace_settings_file(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A workspace ``soxspipe.yaml`` that still holds the removed key changes nothing (DY-1976)."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        extraRecipeSettings={"horne-extraction-profile-global-clipping-sigma": 4.0},
    )

    assert extractor.clippingSigma == 3.0
    assert not hasattr(extractor, "globalClippingSigma")


def test_constructor_builds_a_table_of_every_order_when_no_trace_is_found_and_fallback_is_on(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
        noTraceFallback=True,
        slitLength=8,
    )

    assert extractor.traceFallback is True
    assert extractor.orderPixelTable["order"].tolist() == [10, 11, 12]


def test_constructor_warns_that_the_spectrum_is_a_boxcar_at_the_slit_centre_when_no_trace_is_found(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
        noTraceFallback=True,
        slitLength=8,
    )

    assert extractor.extractionNotes == [
        (
            "WARNING",
            "No object trace was found, so optimal extraction is not possible. The spectrum is a robust boxcar "
            "extraction of a 8-pixel aperture centred on the slit centre (slit position 0 arcsec). "
            "Check that the object is on the slit.",
        )
    ]


def _untraced(log: object, monkeypatch: pytest.MonkeyPatch, **arguments: object) -> tuple[horne_extraction, dict]:
    return _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
        constructorArguments=arguments,
        noTraceFallback="isKnownUntraced" not in arguments or bool(arguments.pop("fallback", True)),
    )


def test_constructor_centres_the_fallback_on_the_given_slit_position_and_names_it(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ACT
    extractor, _ = _untraced(log, monkeypatch, noTraceCentreArcsec=-2.1)

    # ASSERT
    assert extractor.traceFallback is True
    assert extractor.noTraceCentreArcsec == -2.1
    [(_, message)] = extractor.extractionNotes
    assert "centred on slit position -2.10 arcsec, where the nod offset puts the object" in message


def test_constructor_does_not_look_for_a_trace_the_recipe_knows_is_missing(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ACT
    extractor, detectorCall = _untraced(log, monkeypatch, noTraceCentreArcsec=2.5, isKnownUntraced=True)

    # ASSERT
    assert detectorCall == {}
    assert extractor.traceFallback is True
    assert extractor.detectedFraction is None
    assert extractor.orderPixelTable["order"].tolist() == [10, 11, 12]
    assert extractor.flatPassHandoff.objectTracePath is None


def test_constructor_refuses_a_known_untraced_frame_without_the_fallback(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    with pytest.raises(ValueError, match="needs `noTraceFallback`"):
        _untraced(log, monkeypatch, isKnownUntraced=True, fallback=False)


@pytest.mark.parametrize("noTraceFallback", [True, False])
def test_constructor_takes_a_frame_with_no_trace_sample_at_all_as_a_frame_with_no_trace(
    log: object, monkeypatch: pytest.MonkeyPatch, noTraceFallback: bool
) -> None:
    # ARRANGE: THE DETECTOR RAISES WHEN NO SAMPLE OF ANY ORDER HOLDS A TRACE, INSTEAD OF RETURNING NONE
    extractor, _ = _untraced(log, monkeypatch)
    extractor.traceFallback = False
    extractor.noTraceFallback = noTraceFallback

    def detect(**_: object) -> object:
        def get() -> None:
            raise NoObjectTraceError("NO OBJECT TRACE COULD BE FOUND")

        return SimpleNamespace(get=get)

    monkeypatch.setattr(importlib.import_module("soxspipe.commonutils"), "detect_continuum", detect)

    # ACT
    hasTrace = extractor._find_object_trace(False)

    # ASSERT
    assert hasTrace is noTraceFallback
    assert extractor.detectedFraction is None
    assert extractor.traceFallback is noTraceFallback
    assert (extractor.orderPixelTable is None) is not noTraceFallback


def test_constructor_keeps_no_order_table_when_no_trace_is_found_and_fallback_is_off(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
    )

    assert extractor.orderPixelTable is None
    assert extractor.traceFallback is False
    assert extractor.extractionNotes == []


def test_constructor_does_not_flag_a_fallback_when_the_trace_is_found(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        noTraceFallback=True,
    )

    assert extractor.traceFallback is False
    assert extractor.orderPixelTable["order"].tolist() == [10, 10]


@pytest.mark.parametrize(
    ("headerValue", "identifier", "expectedMeasurementOrder"),
    [
        pytest.param("SOXS", "soxs", [4, 1], id="soxs-measures-i-before-r"),
        pytest.param("XSHOOTER", "xsh", [1, 4], id="xshooter-keeps-the-old-order"),
        pytest.param("SHOOT", "xsh", [1, 4], id="shoot-keeps-the-old-order"),
    ],
)
def test_skyline_tuning_after_the_no_trace_fallback_knows_the_instrument(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    headerValue: str,
    identifier: str,
    expectedMeasurementOrder: list[int],
) -> None:
    # ARRANGE
    # THE FALLBACK SKIPS THE TRACE UNPACKING, SO THE INSTRUMENT MUST COME FROM THE CONSTRUCTOR
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"INSTRUME": headerValue},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
        noTraceFallback=True,
    )
    assert extractor.inst == identifier
    measuredOrders: list[int] = []

    def record_measurement(orderDF: pd.DataFrame, order: int, **kwargs: object) -> tuple[float, np.ndarray]:
        measuredOrders.append(int(order))
        return 0.0, np.array([0.0, 0.0])

    extractor._measure_order_shift = record_measurement
    extractor._order_sky_line_snrs = lambda *args: np.array([100.0, 100.0])
    extractor._signed_order_dispersions = lambda *args: {}
    extractor._record_order_shift_qc = lambda *args, **kwargs: None
    extractor._record_order_source_qc = lambda *args, **kwargs: None
    extractor._record_order_error_qc = lambda *args, **kwargs: None
    extractor._record_line_snr_qc = lambda *args: None
    extraction = pd.DataFrame(
        {"order": [1, 4], "wavelengthMean": [600.0, 750.0], "pixelScaleNm": [0.1, 0.1]},
    )

    # ACT
    extractor.tune_wavelength_calibration_to_skylines(extraction, "VIS")

    # ASSERT
    assert measuredOrders == expectedMeasurementOrder


@pytest.mark.parametrize("noTraceFallback", [True, False], ids=["fallback-on", "fallback-off"])
def test_constructor_takes_the_settings_instrument_for_a_no_trace_frame_without_an_instrument_keyword(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    noTraceFallback: bool,
) -> None:
    # ACT
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=False,
        traceFound=False,
        noTraceFallback=noTraceFallback,
        omitHeaderKeys=("INSTRUME",),
    )

    # ASSERT
    assert extractor.inst == "soxs"
    assert extractor.traceFallback is noTraceFallback


def test_odd_slit_length_setting_keeps_its_half_pixel_in_the_half_length(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Keep half of an odd slit-length setting as x.5 so the extracted slit is as long as the setting."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=1,
        slitLength=15,
    )

    assert extractor.slitHalfLength == 7.5


def test_binned_slit_half_length_is_scaled_without_rounding(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Scale the slit half length by the binning and leave whole-row rounding to the image transformer."""
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=1,
        slitLength=15,
        binning=2,
    )

    assert extractor.slitHalfLength == 3.75


@pytest.mark.parametrize(
    ("locationSetIndex", "expectedSequence"),
    [(1, "_1"), (2, "_2"), ("STACK", "_STACK")],
)
def test_offset_extraction_without_cumoff_y_is_suffixed_by_its_location_set(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    locationSetIndex: object,
    expectedSequence: str,
) -> None:
    """Real offset frames carry no CUMOFF Y, so each cycle and the stack take their own product suffix."""
    extractor, captured = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ FIXOFF RA": -2.0, "HIERARCH ESO SEQ FIXOFF DEC": 0.0},
        recipeName="soxs-offset",
        locationSetIndex=locationSetIndex,
    )

    assert extractor.noddingSequence == expectedSequence
    assert captured["locationSetIndex"] == locationSetIndex


@pytest.mark.parametrize("recipeName", ["soxs-stare", "soxs-stare-std"])
@pytest.mark.parametrize("cumulativeOffset", [3.0, -3.0])
@pytest.mark.parametrize("locationSetIndex", [False, 2])
def test_a_stare_recipe_extraction_of_a_nodding_frame_takes_no_nodding_suffix(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    cumulativeOffset: float,
    locationSetIndex: object,
) -> None:
    """A stare spectrum is the one spectrum of its SOF, so the CUMOFF Y of a nod frame must not rename it (DY-2627)."""
    # ACT
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": cumulativeOffset},
        recipeName=recipeName,
        locationSetIndex=locationSetIndex,
    )

    # ASSERT
    assert extractor.noddingSequence == ""


@pytest.mark.parametrize("recipeName", ["soxs-nod", "soxs-nod-std", "soxs-offset"])
@pytest.mark.parametrize(("cumulativeOffset", "suffix"), [(3.0, "_A"), (-3.0, "_B")])
def test_a_nod_or_offset_recipe_extraction_keeps_its_nodding_suffix(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
    cumulativeOffset: float,
    suffix: str,
) -> None:
    """Only the stare recipes drop the suffix; each position of a nod or offset recipe keeps its own (DY-2627)."""
    # ACT
    extractor, _ = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={"HIERARCH ESO SEQ CUMOFF Y": cumulativeOffset},
        recipeName=recipeName,
        locationSetIndex=1,
    )

    # ASSERT
    assert extractor.noddingSequence == f"{suffix}1"


def test_constructor_names_products_without_a_sof_name(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Use the input frame to name products when no SOF name is available."""
    import soxspipe.commonutils as commonutils
    import soxspipe.commonutils.toolkit as toolkit
    from soxspipe.commonutils.base_util import base_util

    extraction_module = importlib.import_module("soxspipe.commonutils.horne_extraction")

    header = instrument_header()
    header["INSTRUME"] = "SOXS"
    frame = CCDData(
        np.ones((3, 3)),
        unit=u.electron,
        meta=header,
        mask=np.zeros((3, 3), dtype=bool),
        uncertainty=StdDevUncertainty(np.ones((3, 3)), unit=u.electron),
    )
    named_frames: list[CCDData] = []

    def initialize_base(
        self: horne_extraction,
        receivedLog: object,
        settings: dict[str, object],
        **_: object,
    ) -> None:
        self.log = receivedLog
        self.settings = settings
        self.dispersionMap = None
        self.kw = lambda name: name
        self.arm = "VIS"
        self.binx = 1
        self.biny = 1
        self.detectorParams = {"dispersion-axis": "x"}
        self.imageMap = pd.DataFrame({"wavelength": [500.0], "slit_position": [0.0]})

    def name_frame(**kwargs: object) -> str:
        named_frames.append(kwargs["frame"])
        return "OBJECT_STARE.fits"

    class MissingTrace:
        detectedFraction = None

        def __init__(self, **_: object) -> None:
            pass

        def get(self) -> tuple[None, None, None, None, None, None]:
            return (None, None, None, None, None, None)

    monkeypatch.setattr(base_util, "__init__", initialize_base)
    monkeypatch.setattr(extraction_module, "filenamer", name_frame)
    monkeypatch.setattr(commonutils, "detect_continuum", MissingTrace)
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: ("products/qc", "products"))

    extractor = horne_extraction(
        log=log,
        settings={},
        recipeSettings={
            "horne-extraction-slit-length": 20,
            "horne-extraction-profile-clipping-sigma": 3,
            "horne-extraction-profile-clipping-iteration-count": 5,
        },
        skySubtractedFrame=frame,
        unflattenedFrame=frame,
        twoDMapPath=None,
        sofName=False,
    )

    assert extractor.filenameTemplate == "OBJECT_STARE.fits"
    assert named_frames == [frame]


def test_extract_writes_order_and_merged_product_contracts(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Write stable extracted-spectrum product metadata; the ASCII file is written later, after flux calibration."""
    import soxspipe.commonutils.phase3 as phase3

    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    _, products, mergedSpectrum, joins, filePath = extractor.extract()

    assert len(calls) == 2
    assert calls[0]["filePath"].endswith("SYNTHETIC_EXTRACTED_ORDERS.fits")
    assert calls[1]["filePath"].endswith("SYNTHETIC_SPECTRUM.fits")
    assert calls[1]["header"]["PRO_TYPE"] == "REDUCED"
    assert calls[1]["header"]["PRO_CATG"] == "SCI_SLIT_FLUX_VIS"
    assert calls[1]["phase3"] == PER_ARM_MODE
    assert calls[1]["extname"] == "SPECTRUM"
    assert not calls[0].get("phase3")
    assert products["product_label"].tolist() == ["EXTRACTED_ORDERS_TABLE", "SPECTRUM_TABLE"]
    assert not list(tmp_path.glob("*.txt"))
    assert filePath == str(tmp_path / "SYNTHETIC_SPECTRUM.fits")
    assert mergedSpectrum["WAVE"].tolist() == [500.0, 502.0]
    assert joins == {"10-11": 501.0}


def test_extract_marks_the_wavelength_column_of_both_tables_as_air(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The real writes of the extracted orders and the merged spectrum carry the air-wavelength UCD (DY-2256)."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""

    # ACT
    extractor.extract()

    # ASSERT
    ucds = {}
    for name, column in (("EXTRACTED_ORDERS", "wavelengthMean"), ("SPECTRUM", "WAVE")):
        with fits.open(tmp_path / f"SYNTHETIC_{name}.fits") as hdus:
            header = hdus[1].header
            index = hdus[1].columns.names.index(column) + 1
            ucds[name] = header.get(f"TUCD{index}")
    assert ucds == {"EXTRACTED_ORDERS": "em.wl;obs.atmos", "SPECTRUM": "em.wl;obs.atmos"}


def _two_on_target_frames(log: object) -> tuple[object, ...]:
    """Return the on-target list of two VIS frames of 600 s."""
    from soxspipe.commonutils.on_target_frames import build_on_target_frames
    from tests.factories.on_target_frames import raw_science_header

    headers = [
        raw_science_header("VIS", mjd=61000.0 + index, exptime=600.0, arcfile=f"SOXS.{index}.fits")
        for index in range(2)
    ]
    return build_on_target_frames(
        headers,
        ["a.fits", "b.fits"],
        lambda alias: {
            "MJDOBS": "MJD-OBS",
            "OBS_ID": "ESO OBS ID",
            "OBS_PROG_ID": "ESO OBS PROG ID",
            "TPL_START": "ESO TPL START",
        }.get(alias, alias),
        "VIS",
        log,
    )


def test_extract_gives_the_merged_spectrum_alone_the_frame_accounting_cards_of_its_on_target_list(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The cards go on the merged spectrum, not on the order table or on the header of the frame (DY-2356)."""
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.skySubtractedFrame.header["EXPTIME"] = 600.0
    extractor.onTargetFrames = _two_on_target_frames(log)
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    # ACT
    extractor.extract()

    # ASSERT
    ordersHeader, mergedHeader = calls[0]["header"], calls[1]["header"]
    assert "NCOMBINE" not in ordersHeader
    assert ordersHeader["EXPTIME"] == 600.0
    assert mergedHeader["EXPTIME"] == mergedHeader["TEXPTIME"] == 1200.0
    assert mergedHeader["NCOMBINE"] == 2
    assert (mergedHeader["PROV1"], mergedHeader["PROV2"]) == ("SOXS.0", "SOXS.1")
    assert extractor.skySubtractedFrame.header["EXPTIME"] == 600.0


def _target_on_target_frames(log: object) -> tuple[object, ...]:
    """Return the on-target list of two VIS frames, the second of which is the earliest and has a target position."""
    from soxspipe.commonutils.keyword_lookup import keyword_lookup
    from soxspipe.commonutils.on_target_frames import build_on_target_frames
    from tests.factories.on_target_frames import raw_science_header

    target = {"HIERARCH ESO TEL TARG ALPHA": 3019.8, "HIERARCH ESO TEL TARG DELTA": -331501.08}
    headers = [
        raw_science_header("VIS", mjd=61000.0, exptime=600.0, arcfile="SOXS.0.fits", RA=7.58343, DEC=-33.25143),
        raw_science_header("VIS", mjd=61000.1, exptime=600.0, arcfile="SOXS.1.fits", RA=7.9, DEC=-33.0, **target),
    ]
    kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get
    return build_on_target_frames(headers, ["a.fits", "b.fits"], kw, "VIS", log)


def test_extract_gives_the_merged_spectrum_the_target_position_and_the_uncalibrated_flux_cards(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The merged spectrum has the decoded target position, not the pointing, and says it is in counts (DY-2357)."""
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.skySubtractedFrame.header["RA"] = 7.9
    extractor.skySubtractedFrame.header["DEC"] = -33.0
    extractor.skySubtractedFrame.header["OBJECT"] = "SN2026ob"
    extractor.onTargetFrames = _target_on_target_frames(log)
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    # ACT
    extractor.extract()

    # ASSERT
    ordersHeader, mergedHeader = calls[0]["header"], calls[1]["header"]
    assert mergedHeader["RA"] == pytest.approx(7.5825, abs=1e-9)
    assert mergedHeader["DEC"] == pytest.approx(-33.2503, abs=1e-9)
    assert (mergedHeader["RADESYS"], mergedHeader["EQUINOX"], mergedHeader["OBJECT"]) == ("FK5", 2000.0, "SN2026ob")
    assert (mergedHeader["FLUXCAL"], mergedHeader["TOT_FLUX"], mergedHeader["FLUXERR"]) == ("UNCALIBRATED", False, -1.0)
    assert "FLUXCAL" not in ordersHeader and ordersHeader["RA"] == 7.9


def test_extract_gives_the_merged_spectrum_alone_the_resolution_and_wavelength_accuracy_cards(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The cards come from the `DISP_TAB` the extraction used and the slit of the frame (DY-2358)."""
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.dispersionMap = disp_tab_with_qcs(tmp_path, **{"WAVE RMS": 0.0036, "WAVE NLINES": 121})
    extractor.scienceHeaders = []
    extractor.skySubtractedFrame.header["SLIT_VIS"] = "SLIT1.0"
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    # ACT
    extractor.extract()

    # ASSERT
    ordersHeader, mergedHeader = calls[0]["header"], calls[1]["header"]
    assert mergedHeader["SPEC_RES"] == 4770
    assert (mergedHeader["LAMRMS"], mergedHeader["LAMNLIN"]) == (0.0036, 121)
    assert mergedHeader["SPEC_ERR"] == pytest.approx(0.0036 / 11.0)
    assert not {"SPEC_RES", "LAMRMS", "LAMNLIN", "SPEC_ERR"} & set(ordersHeader)


def test_extract_gives_the_not_flattened_spectrum_no_resolution_or_accuracy_cards(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The not-flattened spectrum feeds the response only, so it is not stamped with the keywords of a product."""
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.notFlattened = "_NOTFLAT"
    extractor.dispersionMap = disp_tab_with_qcs(tmp_path, **{"WAVE RMS": 0.0036, "WAVE NLINES": 121})
    extractor.scienceHeaders = []
    extractor.skySubtractedFrame.header["SLIT_VIS"] = "SLIT1.0"
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))
    monkeypatch.setattr(horneModule, "write_ascii_spectrum", lambda *_: None)

    # ACT
    extractor.extract()

    # ASSERT
    assert not {"SPEC_RES", "LAMRMS", "LAMNLIN", "SPEC_ERR"} & set(calls[1]["header"])


def test_extract_gives_the_merged_spectrum_alone_spec_sye_from_its_sky_shift_error_qcs(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """``SPEC_SYE`` is the largest ``SKY SHIFT O<n> ERR`` of the extraction's QC table (DY-2359)."""
    import soxspipe.commonutils.phase3 as phase3
    from soxspipe.commonutils.toolkit import append_qc

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.dispersionMap = disp_tab_with_qcs(tmp_path, **{"WAVE RMS": 0.0036, "WAVE NLINES": 121})
    extractor.scienceHeaders = []
    extractor.skySubtractedFrame.header["SLIT_VIS"] = "SLIT1.0"
    for order, errorNm in {1: 0.0182, 3: 0.0285, 4: 0.0031}.items():
        extractor.qc = append_qc(
            extractor.qc, "soxs-stare", f"SKY SHIFT O{order} ERR", errorNm, "c", "d", "d", qcUnit="nm", qcOrder=order
        )
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    # ACT
    extractor.extract()

    # ASSERT
    ordersHeader, mergedHeader = calls[0]["header"], calls[1]["header"]
    assert mergedHeader["SPEC_SYE"] == 0.0285
    assert "SPEC_SYE" not in ordersHeader


def test_extract_gives_the_not_flattened_spectrum_no_spec_sye(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The not-flattened spectrum feeds the response only, so it gets no ``SPEC_SYE`` and no warning for it."""
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.notFlattened = "_NOTFLAT"
    extractor.scienceHeaders = []
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))
    monkeypatch.setattr(horneModule, "write_ascii_spectrum", lambda *_: None)

    # ACT
    extractor.extract()

    # ASSERT
    assert "SPEC_SYE" not in calls[1]["header"]
    assert not [message for level, message in log.messages if level == "warning" and "SPEC_SYE" in message]


def test_the_merged_spectrum_extract_writes_passes_the_frame_accounting_checks_of_the_phase_3_checker(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The stare spectrum of a run with no response, as the extraction writes it, has no frame-accounting finding."""
    from soxspipe.commonutils.phase3_check import check_phase3

    # ARRANGE
    productDir = tmp_path / "stare"
    productDir.mkdir()
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(productDir)
    extractor.noddingSequence = ""
    extractor.qc = qc_table()
    extractor.skySubtractedFrame.header["EXPTIME"] = 600.0
    extractor.skySubtractedFrame.header["ESO SEQ ARM"] = "VIS"
    extractor.onTargetFrames = _two_on_target_frames(log)

    # ACT
    _, _, _, _, filePath = extractor.extract()
    findings = check_phase3(filePath)

    # ASSERT: THE OTHER KEYWORDS OF THE STANDARD ARE THE BUSINESS OF OTHER ISSUES
    assert fits.getheader(filePath)["NCOMBINE"] == 2
    keywords = ("NCOMBINE", "PROV", "OBID", "MJD-END", "MJD-OBS", "EXPTIME", "PROG_ID", "PROGID")
    assert [f.message for f in findings if any(keyword in f.message for keyword in keywords)] == []


def test_extract_without_an_on_target_list_writes_the_header_it_always_wrote(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    import soxspipe.commonutils.phase3 as phase3

    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    calls: list[dict[str, object]] = []
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs))

    # ACT
    extractor.extract()

    # ASSERT
    assert "NCOMBINE" not in calls[1]["header"]


@pytest.mark.parametrize(
    ("notFlattened", "expectedName"),
    [("", "SYNTHETIC_SPECTRUM.fits"), ("_NOTFLAT", "SYNTHETIC_SPECTRUM_NOTFLAT.fits")],
)
def test_extract_writes_a_real_spectrum_file_tagged_sci_slit_flux(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    notFlattened: str,
    expectedName: str,
) -> None:
    """Write the merged spectrum through the real writer, so a crash in a real reduction cannot hide behind a mock."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.notFlattened = notFlattened
    extractor.qc = qc_table()

    # ACT
    _, _, _, _, filePath = extractor.extract()

    # ASSERT
    assert filePath == str(tmp_path / expectedName)
    with fits.open(filePath) as hdus:
        assert hdus[0].header["PRO_CATG"] == "SCI_SLIT_FLUX_VIS"
        assert hdus[1].name == "SPECTRUM"
        assert hdus[1].data["WAVE"].tolist() == [500.0, 502.0]
    assert not list(tmp_path.glob("*EXTRACTED_MERGED*"))


@pytest.mark.parametrize(
    ("notFlattened", "expectedAscii"),
    [("", []), ("_NOTFLAT", ["SYNTHETIC_SPECTRUM_NOTFLAT.txt"])],
)
def test_extract_writes_the_ascii_spectrum_of_a_not_flattened_pass_and_leaves_the_flattened_one_to_the_recipe(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    notFlattened: str,
    expectedAscii: list[str],
) -> None:
    """The not-flattened pass writes its ASCII file at once; the flattened pass leaves it to the recipe (DY-2627)."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    extractor.notFlattened = notFlattened
    extractor.qc = qc_table()

    # ACT
    _, products, _, _, _ = extractor.extract()

    # ASSERT: THE NOT-FLATTENED SPECTRUM HAS NO FITS ROW, SO IT HAS NO ASCII ROW
    assert sorted(path.name for path in tmp_path.glob("*.txt")) == expectedAscii
    assert "SPECTRUM_ASCII" not in products["product_label"].tolist()


def _extract_one_nod_position(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, recipeName: str, cumulativeOffset: float
) -> tuple[list[str], str]:
    """Run ``extract`` for a frame with ``ESO SEQ CUMOFF Y``; return the product labels it registers and its path."""
    from soxspipe.commonutils.toolkit import nodding_sequence_suffix

    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.recipeName = recipeName
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.qc = qc_table()
    # THE SUFFIX THE CONSTRUCTOR BUILDS FOR A FRAME WITH A NODDING OFFSET
    extractor.noddingSequence = nodding_sequence_suffix(
        header={"HIERARCH ESO SEQ CUMOFF Y": cumulativeOffset}, locationSetIndex=False, recipeName=recipeName
    )

    _, products, _, _, filePath = extractor.extract()

    return products["product_label"].tolist(), filePath


@pytest.mark.parametrize("recipeName", ["soxs-nod", "soxs-nod-std", "soxs-offset"])
def test_a_nod_mode_extraction_of_one_position_registers_no_merged_table(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    recipeName: str,
) -> None:
    """The nod recipes register the stacked table themselves, so a single position adds no row (DY-1361)."""
    # ACT
    labels, _ = _extract_one_nod_position(log, monkeypatch, tmp_path, recipeName, 3.0)

    # ASSERT
    assert labels == ["EXTRACTED_ORDERS_TABLE_A"]


@pytest.mark.parametrize("recipeName", ["soxs-nod", "soxs-nod-std", "soxs-offset"])
@pytest.mark.parametrize(("cumulativeOffset", "suffix"), [(3.0, "_A"), (-3.0, "_B")])
def test_a_nod_mode_extraction_of_one_position_writes_an_ascii_spectrum_beside_its_fits_and_registers_no_row(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    recipeName: str,
    cumulativeOffset: float,
    suffix: str,
) -> None:
    """Every ``*SPECTRUM*.fits`` has a ``.txt`` of the same stem; a position registers no ASCII row (DY-2627)."""
    # ACT
    labels, filePath = _extract_one_nod_position(log, monkeypatch, tmp_path, recipeName, cumulativeOffset)

    # ASSERT
    assert filePath == str(tmp_path / f"SYNTHETIC_SPECTRUM{suffix}.fits")
    assert (tmp_path / f"SYNTHETIC_SPECTRUM{suffix}.txt").is_file()
    assert "SPECTRUM_ASCII" not in labels


WRITE_WAVE_GRID = np.array([500.12345, 502.98765])
WRITE_FLUX_COUNTS = np.array([1.23456, 3.65432], dtype=np.float32)
WRITE_VARIANCE = np.array([4.0, 9.0], dtype=np.float32)
WRITE_FLUX_DENSITY = np.array([0.123456, 0.345678])


def _extract_and_snapshot_merged_table(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, instrument: str, errorColumn: str
) -> tuple[object, pd.DataFrame]:
    """Run ``extract`` on a merge that returns known columns and return the table written and the spectrum returned.

    ``errorColumn`` is ``ERR_COUNTS`` (the SOXS layout, holding the error) or ``VARIANCE`` (the X-Shooter layout).
    """
    import soxspipe.commonutils.phase3 as phase3

    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.inst = instrument
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    error = np.sqrt(WRITE_VARIANCE) if errorColumn == "ERR_COUNTS" else WRITE_VARIANCE

    def build_merged_spectrum(_: object) -> tuple[pd.DataFrame, dict[str, float]]:
        # BUILT ONE COLUMN AT A TIME WITH MIXED UNITS, AS merge_extracted_orders BUILDS IT
        merged = pd.DataFrame()
        merged["WAVE"] = WRITE_WAVE_GRID * u.nm
        merged["FLUX_COUNTS"] = WRITE_FLUX_COUNTS * u.electron
        merged[errorColumn] = error * u.electron
        merged["SKY_COUNTS"] = WRITE_VARIANCE * u.electron
        merged["SNR"] = merged["FLUX_COUNTS"].values / np.sqrt(WRITE_VARIANCE)
        merged["FLUX_DENSITY_COUNTS"] = WRITE_FLUX_DENSITY * u.electron / u.nm
        return merged, {"10-11": 501.0}

    extractor.merge_extracted_orders = build_merged_spectrum
    writtenTables: dict[str, object] = {}

    def snapshot_written_table(**kwargs: object) -> None:
        writtenTables[kwargs["filePath"]] = kwargs["tables"][0].copy()

    monkeypatch.setattr(phase3, "write_fits_table_to_disk", snapshot_written_table)

    _, _, mergedSpectrum, _, _ = extractor.extract()
    return writtenTables[str(tmp_path / "SYNTHETIC_SPECTRUM.fits")], mergedSpectrum


def test_extract_writes_the_soxs_merged_counts_without_rounding(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The SOXS merged table keeps the counts and the flux density at full precision; only the SNR is rounded (DY-2350).

    The wavelength of the log grid is not rounded either (DY-2348). The returned spectrum keeps its Quantity columns.
    """
    # ACT
    mergedTable, mergedSpectrum = _extract_and_snapshot_merged_table(log, monkeypatch, tmp_path, "soxs", "ERR_COUNTS")

    # ASSERT
    assert mergedTable.colnames == ["WAVE", "FLUX_COUNTS", "ERR_COUNTS", "SKY_COUNTS", "SNR", "FLUX_DENSITY_COUNTS"]
    assert mergedTable["WAVE"].tolist() == WRITE_WAVE_GRID.tolist()
    assert np.asarray(mergedTable["FLUX_COUNTS"]).tolist() == WRITE_FLUX_COUNTS.tolist()
    assert np.asarray(mergedTable["FLUX_DENSITY_COUNTS"]).tolist() == WRITE_FLUX_DENSITY.tolist()
    assert np.asarray(mergedTable["ERR_COUNTS"]).tolist() == np.sqrt(WRITE_VARIANCE).tolist()
    assert np.asarray(mergedTable["SKY_COUNTS"]).tolist() == WRITE_VARIANCE.tolist()
    assert mergedTable["SNR"].tolist() == [round(float(snr), 2) for snr in WRITE_FLUX_COUNTS / np.sqrt(WRITE_VARIANCE)]
    assert np.asarray(mergedSpectrum["SNR"].values.value) == pytest.approx(
        WRITE_FLUX_COUNTS / np.sqrt(WRITE_VARIANCE), rel=1e-6
    )
    assert all(hasattr(wave, "value") for wave in mergedSpectrum["WAVE"])
    assert [wave.value for wave in mergedSpectrum["WAVE"]] == pytest.approx(WRITE_WAVE_GRID.tolist(), rel=1e-12)
    # THE NOD STACKER READS EACH WAVE AS A QUANTITY
    assert mergedSpectrum["WAVE"].apply(lambda x: round(float(x.value), 4)).tolist() == [500.1234, 502.9876]


def test_extract_rounds_the_xshooter_merged_table_and_keeps_its_variance_column(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """X-Shooter keeps the 2-decimal wavelength, the 3-decimal counts and its VARIANCE column (DY-2350)."""
    # ACT
    mergedTable, mergedSpectrum = _extract_and_snapshot_merged_table(log, monkeypatch, tmp_path, "xsh", "VARIANCE")

    # ASSERT
    assert mergedTable.colnames == ["WAVE", "FLUX_COUNTS", "VARIANCE", "SKY_COUNTS", "SNR", "FLUX_DENSITY_COUNTS"]
    assert mergedTable["WAVE"].tolist() == [500.12, 502.99]
    assert mergedTable["FLUX_COUNTS"].tolist() == [1.235, 3.654]
    assert mergedTable["FLUX_DENSITY_COUNTS"].tolist() == [0.123, 0.346]
    assert np.asarray(mergedTable["VARIANCE"]).tolist() == WRITE_VARIANCE.tolist()
    assert np.asarray(mergedSpectrum["SNR"].values.value) == pytest.approx(
        WRITE_FLUX_COUNTS / np.sqrt(WRITE_VARIANCE), rel=1e-6
    )
    assert [wave.value for wave in mergedSpectrum["WAVE"]] == pytest.approx(WRITE_WAVE_GRID.tolist(), rel=1e-12)


@pytest.mark.parametrize("recipeName", ["soxs-stare", "soxs-nod", "soxs-offset"])
def test_extract_labels_every_product_row_with_the_running_recipe(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    recipeName: str,
) -> None:
    """Record the recipe the extraction was built with on each product row it adds."""
    import soxspipe.commonutils.phase3 as phase3

    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=product_table().iloc[0:0])
    extractor.recipeName = recipeName
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.productDir = str(tmp_path)
    extractor.noddingSequence = ""
    monkeypatch.setattr(phase3, "write_fits_table_to_disk", lambda **kwargs: None)

    _, products, _, _, _ = extractor.extract()

    assert products["product_label"].tolist() == ["EXTRACTED_ORDERS_TABLE", "SPECTRUM_TABLE"]
    assert products["soxspipe_recipe"].tolist() == [recipeName] * 2


@pytest.mark.parametrize("recipeName", ["soxs-stare", "soxs-nod", "soxs-offset"])
def test_plot_extracted_spectrum_qc_labels_product_row_with_the_running_recipe(
    log: object,
    tmp_path: Path,
    recipeName: str,
) -> None:
    """Record the recipe the extraction was built with on the QC plot row."""
    extractor = _extractor(log)
    wavelengths = np.linspace(500.0, 523.0, 24)
    extractor.recipeName = recipeName
    extractor.arm = "VIS"
    extractor.settings = {"PAE": False}
    extractor.skylinesDF = pd.DataFrame({"WAVELENGTH": [510.0], "FLUX": [3.0]})
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = ""
    extractor.notFlattened = ""
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.products = product_table().iloc[0:0]
    extractions = [
        pd.DataFrame(
            {
                "order": [10] * len(wavelengths),
                "wavelengthMean": wavelengths,
                "extractedFluxOptimal": np.linspace(2.0, 4.0, len(wavelengths)),
                "extractedFluxBoxcarRobust": np.linspace(1.0, 3.0, len(wavelengths)),
                "varianceSpectrum": np.ones(len(wavelengths)),
                "skyFlux": np.linspace(0.2, 0.5, len(wavelengths)),
                "snr": np.linspace(3.0, 6.0, len(wavelengths)),
            }
        )
    ]

    extractor.plot_extracted_spectrum_qc(extractions)

    assert extractor.products["product_label"].tolist() == ["EXTRACTED_ORDERS_QC_PLOT"]
    assert extractor.products["soxspipe_recipe"].tolist() == [recipeName]


def _spectrum_qc_extraction(order: int, wavelengths: np.ndarray, variance: np.ndarray) -> pd.DataFrame:
    """One order of extraction with the columns that ``plot_extracted_spectrum_qc`` reads."""
    return pd.DataFrame(
        {
            "order": [order] * len(wavelengths),
            "wavelengthMean": wavelengths,
            "extractedFluxOptimal": np.linspace(20.0, 40.0, len(wavelengths)),
            "extractedFluxBoxcarRobust": np.linspace(10.0, 30.0, len(wavelengths)),
            "varianceSpectrum": variance,
            "skyFlux": np.linspace(0.2, 0.5, len(wavelengths)),
            "snr": np.linspace(3.0, 6.0, len(wavelengths)),
        }
    )


@pytest.mark.parametrize("isPae", [False, True], ids=["standard", "pae"])
def test_the_optimal_flux_panel_of_the_extracted_spectrum_qc_plot_shows_the_error_from_the_variance(
    log: object,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    isPae: bool,
) -> None:
    """The 1-sigma error, the square root of the variance spectrum, is drawn on the optimal-flux panel (DY-1333)."""
    # ARRANGE
    figures = spy_figures(monkeypatch)
    draw_instead_of_saving(monkeypatch)
    extractor = _extractor(log)
    extractor.recipeName = "soxs-stare"
    extractor.arm = "VIS"
    extractor.settings = {"PAE": isPae}
    extractor.traceFallback = False
    extractor.skylinesDF = None
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = ""
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.products = product_table().iloc[0:0]
    wavelengths = np.linspace(500.0, 523.0, 24)
    variances = {10: np.linspace(4.0, 9.0, 24), 11: np.linspace(16.0, 25.0, 24)}
    extractions = [
        _spectrum_qc_extraction(order, wavelengths + 30.0 * i, v) for i, (order, v) in enumerate(variances.items())
    ]

    # ACT
    extractor.plot_extracted_spectrum_qc(extractions)

    # ASSERT: ONE ERROR LINE PER ORDER ON THE TOP PANEL, ONE LEGEND ENTRY, AND THE LAYOUT IS UNCHANGED
    figure = figures[-1]
    assert len(figure.axes) == 4
    assert tuple(figure.get_size_inches()) == (14, 12)
    optimalPanel = figure.axes[0]
    errorLines = [line for line in optimalPanel.get_lines() if line.get_gid() == EXTRACTION_ERROR_LABEL]
    assert len(errorLines) == len(variances)
    for errorLine, variance in zip(errorLines, variances.values(), strict=True):
        np.testing.assert_allclose(errorLine.get_ydata(), np.sqrt(variance[10:-10]))
    legendLabels = [text.get_text() for text in optimalPanel.get_legend().get_texts()]
    assert legendLabels.count(EXTRACTION_ERROR_LABEL) == 1
    for otherPanel in figure.axes[1:]:
        assert not any(line.get_gid() == EXTRACTION_ERROR_LABEL for line in otherPanel.get_lines())


def _spectrum_qc_extractor(log: object, tmp_path: Path) -> horne_extraction:
    """An extractor with the attributes that ``plot_extracted_spectrum_qc`` reads, on the standard plot path."""
    extractor = _extractor(log)
    extractor.recipeName = "soxs-stare"
    extractor.arm = "VIS"
    extractor.settings = {"PAE": False}
    extractor.traceFallback = False
    extractor.skylinesDF = None
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = ""
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.products = product_table().iloc[0:0]
    return extractor


def test_an_order_too_short_to_trim_draws_no_error_line_and_leaves_the_legend_entry_to_the_next_order(
    log: object,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: THE PLOT TRIMS 10 SAMPLES FROM EACH END, SO A 15-SAMPLE ORDER HAS NOTHING LEFT TO DRAW
    figures = spy_figures(monkeypatch)
    draw_instead_of_saving(monkeypatch)
    extractor = _spectrum_qc_extractor(log, tmp_path)
    shortOrder = _spectrum_qc_extraction(10, np.linspace(500.0, 514.0, 15), np.full(15, 4.0))
    fullOrder = _spectrum_qc_extraction(11, np.linspace(530.0, 553.0, 24), np.full(24, 9.0))

    # ACT
    extractor.plot_extracted_spectrum_qc([shortOrder, fullOrder])

    # ASSERT
    optimalPanel = figures[-1].axes[0]
    errorLines = [line for line in optimalPanel.get_lines() if line.get_gid() == EXTRACTION_ERROR_LABEL]
    assert len(errorLines) == 1
    assert errorLines[0].get_label() == EXTRACTION_ERROR_LABEL
    np.testing.assert_allclose(errorLines[0].get_ydata(), np.full(4, 3.0))


def test_a_negative_or_missing_variance_leaves_a_gap_in_the_error_line_with_no_runtime_warning(
    log: object,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    figures = spy_figures(monkeypatch)
    draw_instead_of_saving(monkeypatch)
    extractor = _spectrum_qc_extractor(log, tmp_path)
    variance = np.full(24, 4.0)
    variance[11] = -1.0
    variance[12] = np.nan
    extraction = _spectrum_qc_extraction(10, np.linspace(500.0, 523.0, 24), variance)

    # ACT
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        extractor.plot_extracted_spectrum_qc([extraction])

    # ASSERT
    optimalPanel = figures[-1].axes[0]
    errorLines = [line for line in optimalPanel.get_lines() if line.get_gid() == EXTRACTION_ERROR_LABEL]
    np.testing.assert_allclose(errorLines[0].get_ydata(), [2.0, np.nan, np.nan, 2.0])


def test_plot_extracted_spectrum_qc_writes_pdf_and_product_record(
    log: object,
    tmp_path: Path,
) -> None:
    """Write the public extracted-spectrum diagnostic with its product contract."""
    extractor = _extractor(log)
    wavelengths = np.linspace(500.0, 523.0, 24)
    extractor.recipeName = "soxs-nod"
    extractor.arm = "VIS"
    extractor.settings = {"PAE": False}
    extractor.skylinesDF = pd.DataFrame({"WAVELENGTH": [510.0], "FLUX": [3.0]})
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = "_AB"
    extractor.notFlattened = ""
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.products = product_table().iloc[0:0]
    extractions = [
        pd.DataFrame(
            {
                "order": [10] * len(wavelengths),
                "wavelengthMean": wavelengths,
                "extractedFluxOptimal": np.linspace(2.0, 4.0, len(wavelengths)),
                "extractedFluxBoxcarRobust": np.linspace(1.0, 3.0, len(wavelengths)),
                "varianceSpectrum": np.ones(len(wavelengths)),
                "skyFlux": np.linspace(0.2, 0.5, len(wavelengths)),
                "snr": np.linspace(3.0, 6.0, len(wavelengths)),
            }
        )
    ]

    result = extractor.plot_extracted_spectrum_qc(extractions)

    expectedPath = tmp_path / "SYNTHETIC_EXTRACTED_ORDERS_QC_PLOT_AB.pdf"
    assert result is None
    assert expectedPath.is_file()
    assert expectedPath.read_bytes().startswith(b"%PDF")
    assert extractor.products["product_label"].tolist() == ["EXTRACTED_ORDERS_QC_PLOT_AB"]
    assert extractor.products.loc[0, "file_path"] == str(expectedPath)


def _slit_drift_extractor(
    log: object,
    tmp_path: Path,
    products: bool | pd.DataFrame,
    notFlattened: str = "",
    qc: bool | pd.DataFrame | None = None,
    orderCoeffs: tuple[float, float] = (1.0, -599.0),
    fallbackFlags: tuple[bool, bool] = (False, True),
) -> tuple[horne_extraction, SimpleNamespace]:
    """Build an extractor and a transformer stand-in carrying the slit-drift attributes.

    Order 10 (red) has the linear slit-centre fit ``orderCoeffs``; order 11 (blue) is flat at 0.25 arcsec.
    """
    extractor = _extractor(log)
    extractor.qc = pd.DataFrame() if qc is None else qc
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = "_A1"
    extractor.notFlattened = notFlattened
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.recipeName = "soxs-nod"
    extractor.products = products
    extractor.arm = "VIS"
    extractor.dispersionMap = False
    orderPixelTable = pd.DataFrame(
        {
            "order": [10, 10, 10, 11],
            "wavelength": [600.0, 601.0, 602.0, 500.0],
            "slit_position": [1.1, 1.9, 3.2, 0.5],
        }
    )
    transformer = SimpleNamespace(
        orderPixelTable=orderPixelTable,
        uniqueOrders=[10, 11],
        orderSlitCentreCoeffs=[np.array(orderCoeffs), np.array([0.25])],
        wlMinMax=[(600.0, 602.0), (500.0, 501.0)],
        orderSlitCentreFallback=list(fallbackFlags),
        globalSlitCentreArcsec=0.25,
    )
    return extractor, transformer


def test_plot_slit_drift_qc_writes_pdf_and_product_record(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, product_table().iloc[0:0])

    # ACT
    result = extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    expectedPath = tmp_path / "SYNTHETIC_SLIT_DRIFT_QC_PLOT_A1.pdf"
    assert result is None
    assert expectedPath.read_bytes().startswith(b"%PDF")
    assert extractor.products["product_label"].tolist() == ["SLIT_DRIFT_QC_PLOT_A1"]
    assert extractor.products.loc[0, "file_path"] == str(expectedPath)
    assert extractor.products.loc[0, "file_name"] == expectedPath.name
    assert extractor.products.loc[0, "file_type"] == "PDF"
    assert extractor.products.loc[0, "label"] == "QC"
    assert extractor.products.loc[0, "soxspipe_recipe"] == "soxs-nod"


def test_plot_slit_drift_qc_writes_file_but_no_row_when_products_disabled(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert (tmp_path / "SYNTHETIC_SLIT_DRIFT_QC_PLOT_A1.pdf").is_file()
    assert extractor.products is False


def test_plot_slit_drift_qc_writes_nothing_for_the_not_flattened_re_extraction(log: object, tmp_path: Path) -> None:
    # ARRANGE
    products = product_table().iloc[0:0]
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products, notFlattened="_NOTFLAT")

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert list(tmp_path.glob("*.pdf")) == []
    assert extractor.products.empty


def _pinhole_extractor(log: object, tmp_path: Path, dispersionMap: object) -> tuple[horne_extraction, SimpleNamespace]:
    """Build a slit-drift extractor with a science header and a disp-map path to read the pinhole header from."""
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False)
    extractor.kw = {"MJDOBS": "MJD-OBS", "DATE_OBS": "DATE-OBS", "ABSROT": "ABSROT"}.get
    extractor.dispersionMap = dispersionMap
    extractor.skySubtractedFrame = SimpleNamespace(header=fits.Header({"MJD-OBS": 60000.5, "ABSROT": 10.0}))
    return extractor, transformer


def _capture_slit_drift_plot(monkeypatch: pytest.MonkeyPatch) -> dict[str, object]:
    """Replace the plot function with one that records its keyword arguments and writes no figure."""
    slit_drift_qc = importlib.import_module("soxspipe.commonutils.slit_drift_qc")

    captured: dict[str, object] = {}
    monkeypatch.setattr(slit_drift_qc, "plot_slit_drift_qc", lambda *args, **kwargs: captured.update(kwargs))
    return captured


def test_plot_slit_drift_qc_passes_the_pinhole_offset_labels_read_from_the_disp_map(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    dispMapPath = tmp_path / "DISP_TAB_VIS.fits"
    pinholeHeader = fits.Header({"MJD-OBS": 60000.5 - 42.0 / 1440.0, "ABSROT": 13.2})
    fits.HDUList([fits.PrimaryHDU(header=pinholeHeader)]).writeto(dispMapPath)
    extractor, transformer = _pinhole_extractor(log, tmp_path, str(dispMapPath))
    captured = _capture_slit_drift_plot(monkeypatch)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert captured["extraLabels"] == [
        "science - multi-pinhole obs time = +42.0 min",
        "science - multi-pinhole rotator angle (ABSROT) = -3.2 deg",
    ]


@pytest.mark.parametrize("missingMap", [False, "does_not_exist.fits"])
def test_plot_slit_drift_qc_still_writes_the_pdf_when_the_disp_map_cannot_be_read(
    log: object, tmp_path: Path, missingMap: object
) -> None:
    # ARRANGE
    dispersionMap = str(tmp_path / missingMap) if missingMap else missingMap
    extractor, transformer = _pinhole_extractor(log, tmp_path, dispersionMap)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert (tmp_path / "SYNTHETIC_SLIT_DRIFT_QC_PLOT_A1.pdf").read_bytes().startswith(b"%PDF")


def test_plot_slit_drift_qc_passes_no_labels_when_the_disp_map_cannot_be_read(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor, transformer = _pinhole_extractor(log, tmp_path, False)
    captured = _capture_slit_drift_plot(monkeypatch)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert captured["extraLabels"] is None


def _qc_row(extractor: horne_extraction, qcName: str) -> pd.Series:
    return extractor.qc[extractor.qc["qc_name"] == qcName].iloc[0]


def test_plot_slit_drift_qc_records_the_slit_drift_qc_in_arcsec(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    row = _qc_row(extractor, "SLIT DRIFT")
    assert row["qc_value"] == pytest.approx(1.8)
    assert row["qc_unit"] == "arcsec"
    assert row["qc_comment"] == "Slit position drift of the object trace, reddest minus bluest wavelength"
    assert row["soxspipe_recipe"] == "soxs-nod"
    assert row["obs_date_utc"] == "2024-01-02T03:04:05"
    assert bool(row["to_header"]) is True


def test_plot_slit_drift_qc_rounds_the_drift_to_three_decimals(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False, orderCoeffs=(1.00049, -599.0))

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert _qc_row(extractor, "SLIT DRIFT")["qc_value"] == 1.801


def test_plot_slit_drift_qc_records_no_zero_crossing_qc_when_the_trace_stays_on_one_side(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert extractor.qc["qc_name"].tolist() == ["SLIT DRIFT"]


def test_plot_slit_drift_qc_records_the_wavelength_where_the_trace_crosses_slit_zero(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False, orderCoeffs=(1.0, -601.0))

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    row = _qc_row(extractor, "SLIT ZERO WLEN")
    assert row["qc_value"] == pytest.approx(601.0)
    assert row["qc_unit"] == "nm"
    assert row["qc_comment"] == "Wavelength where the object trace crosses slit position 0"
    assert bool(row["to_header"]) is True
    assert extractor.qc["reduction_date_utc"].nunique() == 1


def test_plot_slit_drift_qc_records_only_the_bluest_crossing_and_logs_the_others(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False, orderCoeffs=(1.0, -601.0))
    transformer.uniqueOrders.append(12)
    transformer.orderSlitCentreCoeffs.append(np.array([-1.0, 701.0]))
    transformer.wlMinMax.append((700.0, 702.0))
    transformer.orderSlitCentreFallback.append(False)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    zeroRows = extractor.qc[extractor.qc["qc_name"] == "SLIT ZERO WLEN"]
    assert zeroRows["qc_value"].tolist() == pytest.approx([601.0])
    infos = [message for level, message in log.messages if level == "info"]
    assert any("701.0" in message and "crosses slit position 0" in message for message in infos)


def test_plot_slit_drift_qc_warns_and_skips_the_drift_qc_when_every_order_fell_back(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False, fallbackFlags=(True, True))

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert extractor.qc.empty
    warnings_ = [message for level, message in log.messages if level == "warning"]
    assert any("fell back" in message for message in warnings_)
    assert (tmp_path / "SYNTHETIC_SLIT_DRIFT_QC_PLOT_A1.pdf").is_file()


def test_plot_slit_drift_qc_leaves_a_disabled_qc_table_alone(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(log, tmp_path, products=False, qc=False)

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert extractor.qc is False
    assert (tmp_path / "SYNTHETIC_SLIT_DRIFT_QC_PLOT_A1.pdf").is_file()


def test_plot_slit_drift_qc_records_no_qc_for_the_not_flattened_re_extraction(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor, transformer = _slit_drift_extractor(
        log, tmp_path, products=False, notFlattened="_NOTFLAT", orderCoeffs=(1.0, -601.0)
    )

    # ACT
    extractor.plot_slit_drift_qc(transformer)

    # ASSERT
    assert extractor.qc.empty


SYNTHETIC_PIXEL_NM = 0.05


def _flat_topped_dipped_line(wavelength: np.ndarray, centre: float) -> np.ndarray:
    """Wide-slit sky line: a smooth-edged top hat with a dip off its middle, so its two horns differ."""
    from scipy.special import erf

    halfWidth, edgeSigma = 0.15, 0.04
    topHat = 0.5 * (
        erf((wavelength - centre + halfWidth) / edgeSigma) - erf((wavelength - centre - halfWidth) / edgeSigma)
    )
    # THE DIP SITS LEFT OF CENTRE, SO THE RIGHT HORN IS THE BRIGHTEST SAMPLE
    dip = 1.0 - 0.3 * np.exp(-0.5 * ((wavelength - centre + 0.03) / 0.05) ** 2)
    return 1.0 + 20.0 * topHat * dip


def test_skyline_tuning_recovers_the_offset_of_a_flat_topped_line_with_a_central_dip(
    log: object,
) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.debug = False
    # TWO LINES, BECAUSE AN ORDER SHIFT NEEDS TWO DISTINCT CATALOGUE LINES (DY-2731)
    catalogueLines = np.array([506.0, 514.0])
    trueOffsetNm = 0.137
    wavelength = np.arange(500.0, 520.0, SYNTHETIC_PIXEL_NM)
    skyFlux = 1.0 + sum(_flat_topped_dipped_line(wavelength, line + trueOffsetNm) - 1.0 for line in catalogueLines)
    extraction = pd.DataFrame(
        {
            "order": 1,
            "wavelengthMean": wavelength,
            "pixelScaleNm": SYNTHETIC_PIXEL_NM,
            "skyFlux": skyFlux,
        }
    )
    extractor._get_local_skylines_for_order = lambda *args: (catalogueLines, catalogueLines)
    recordedShifts: list[float] = []
    extractor._record_order_shift_qc = lambda order, shift, shiftPx=None: recordedShifts.append(shift)
    extractor._record_order_source_qc = lambda *args, **kwargs: None
    extractor._record_flexure_qcs = lambda *args, **kwargs: None
    extractor._signed_order_dispersions = lambda *args: {}
    extractor.detectorParams = {}

    # ACT
    extractor.tune_wavelength_calibration_to_skylines(extraction, "NIR")

    # ASSERT
    assert recordedShifts == [pytest.approx(-trueOffsetNm, abs=0.1 * SYNTHETIC_PIXEL_NM)]


def test_peak_centres_merge_both_horns_of_one_line_into_its_half_maximum_midpoint(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    wavelength = np.arange(500.0, 520.0, SYNTHETIC_PIXEL_NM)
    sky = _flat_topped_dipped_line(wavelength, 510.0)
    hornPeaks = np.array([np.argmax(np.where(wavelength < 509.97, sky, 0)), np.argmax(sky)])

    # ACT
    centres = extractor._measure_peak_centres(wavelength, sky, hornPeaks)

    # ASSERT
    assert hornPeaks[0] != hornPeaks[1]
    assert centres.tolist() == [pytest.approx(510.0, abs=0.1 * SYNTHETIC_PIXEL_NM)]


def test_peak_centres_drop_a_line_whose_half_maximum_runs_off_the_order_end(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    wavelength = np.arange(500.0, 520.0, SYNTHETIC_PIXEL_NM)
    sky = _flat_topped_dipped_line(wavelength, 500.05) + _flat_topped_dipped_line(wavelength, 510.0) - 1.0
    peaks = np.array([np.argmax(np.where(wavelength < 505.0, sky, 0)), np.argmax(np.where(wavelength > 505.0, sky, 0))])

    # ACT
    centres = extractor._measure_peak_centres(wavelength, sky, peaks)

    # ASSERT
    assert centres.tolist() == [pytest.approx(510.0, abs=0.1 * SYNTHETIC_PIXEL_NM)]


def test_peak_centres_skip_peaks_that_do_not_rise_above_the_local_baseline(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    wavelength = np.arange(500.0, 520.0, SYNTHETIC_PIXEL_NM)
    sky = np.ones_like(wavelength)
    sky[100] = np.nan

    # ACT
    centres = extractor._measure_peak_centres(wavelength, sky, np.array([50, 100]))

    # ASSERT
    assert centres.size == 0


def _gaussian(pixels: np.ndarray, centre: float, sigma: float, height: float = 10.0) -> np.ndarray:
    return height * np.exp(-0.5 * ((pixels - centre) / sigma) ** 2)


def test_peak_centres_keep_the_centre_of_a_narrow_symmetric_line(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 100.37, sigma=1.3)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.37, abs=0.1)]


def test_peak_centres_give_one_centre_for_two_horns_on_a_sloped_baseline(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 0.01 * pixels
    sky[95:106] += [5, 10, 10, 9, 8, 8, 8, 9, 10, 10, 5]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([96, 104]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.0, abs=0.1)]


def test_peak_centres_give_one_centre_when_the_valley_stays_above_half_of_the_lower_peak(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # VALLEY 6 IS 0.6 OF THE LOWER HORN, LIKE THE 0.74-0.99 DIPS OF REAL 5-ARCSEC LINES
    sky[98:103] = [10, 10, 6, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([99, 102]))

    # ASSERT
    # HALF OF THE BRIGHTEST SAMPLE (6) IS CROSSED AT 97.6 AND 102.5
    assert centres.tolist() == [pytest.approx(100.05, abs=1e-6)]


def test_peak_centres_give_two_centres_when_the_valley_falls_below_half_of_the_lower_peak(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # VALLEY 3 IS 0.3 OF THE LOWER PEAK: BETWEEN REAL 1-ARCSEC VALLEYS (<= 0.11) AND 5-ARCSEC DIPS (>= 0.74)
    sky[98:103] = [10, 10, 3, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([99, 102]))

    # ASSERT
    # LEFT LINE CROSSES ITS HALF MAXIMUM (5) AT 97.5 AND 99 + 5/7; RIGHT LINE (6) AT 100 + 1/3 AND 102.5
    assert centres.tolist() == [
        pytest.approx(0.5 * (97.5 + 99.0 + 5.0 / 7.0), abs=1e-6),
        pytest.approx(0.5 * (100.0 + 1.0 / 3.0 + 102.5), abs=1e-6),
    ]


def test_peak_centres_judge_the_valley_against_the_lower_peak(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # VALLEY 3 IS 0.75 OF THE LOWER PEAK (4) BUT ONLY 0.25 OF THE HIGHER ONE (12)
    sky[98:103] = [4, 4, 3, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([99, 102]))

    # ASSERT
    # ONE LINE; THE LOW SHOULDER STAYS BELOW HALF MAXIMUM (6), WHICH IS CROSSED AT 100 + 1/3 AND 102.5
    assert centres.tolist() == [pytest.approx(0.5 * (100.0 + 1.0 / 3.0 + 102.5), abs=1e-6)]


def test_peak_centres_give_two_centres_when_the_dip_reaches_the_baseline(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # A DIP TO THE BASELINE CANNOT BE TOLD FROM A RESOLVED DOUBLET, SO IT IS TWO LINES
    sky[98:103] = [10, 10, 0, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([98, 102]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(98.5, abs=1e-6), pytest.approx(101.5, abs=1e-6)]


def test_peak_centres_keep_an_equal_height_doublet_whose_valley_falls_below_half_apart(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 97.0, sigma=1.5) + _gaussian(pixels, 103.0, sigma=1.5)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([97, 103]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(97.0, abs=0.3), pytest.approx(103.0, abs=0.3)]


def test_peak_centres_keep_a_faint_line_on_the_wing_of_a_bright_line(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 100.0, sigma=2.0, height=100.0) + _gaussian(pixels, 108.0, sigma=1.0, height=4.0)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100, 108]))

    # ASSERT
    # THE BRIGHT LINE'S WING STILL LIFTS THE FAINT LINE'S BLUE SIDE, PULLING ITS CENTRE ABOUT 0.2 SAMPLES BLUEWARD
    assert centres.tolist() == [pytest.approx(100.0, abs=0.1), pytest.approx(108.0, abs=0.3)]


def test_peak_centres_give_one_centre_when_a_nan_sits_in_the_valley(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    sky[98:103] = [10, 10, np.nan, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([99, 102]))

    # ASSERT
    # HALF OF THE BRIGHTEST SAMPLE (6) IS CROSSED AT 97.6 AND 102.5
    assert centres.tolist() == [pytest.approx(100.05, abs=1e-6)]


def test_peak_centres_give_one_centre_when_the_valley_is_exactly_the_valley_fraction(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # VALLEY 5 IS EXACTLY 0.5 OF THE LOWER PEAK (10)
    sky[98:103] = [10, 10, 5, 12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([99, 102]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.05, abs=1e-6)]


def test_peak_centres_join_a_chain_only_where_each_adjacent_valley_is_high(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # A-B VALLEY 7 OF 10 JOINS; B-C VALLEY 0 SPLITS
    sky[95:100] = [10, 10, 7, 10, 10]
    sky[103:105] = [12, 12]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([95, 98, 103]))

    # ASSERT
    # A-B CROSSES HALF MAXIMUM (5) AT 94.5 AND 99.5; C CROSSES 6 AT 102.5 AND 104.5
    assert centres.tolist() == [pytest.approx(97.0, abs=1e-6), pytest.approx(103.5, abs=1e-6)]


def test_peak_centres_join_a_chain_whose_adjacent_valleys_are_all_high(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.zeros_like(pixels)
    # EACH ADJACENT VALLEY (6) KEEPS 0.6 OF THE LOWER PEAK B (10); A AND C ALONE (20) WOULD NOT JOIN ACROSS IT
    sky[95:102] = [20, 20, 6, 10, 6, 20, 20]

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([96, 98, 100]))

    # ASSERT
    # ONE LINE CROSSING HALF MAXIMUM (10) AT 94.5 AND 101.5
    assert centres.tolist() == [pytest.approx(98.0, abs=1e-6)]


def test_peak_centres_reject_non_integral_peak_indices(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="integer"):
        extractor._measure_peak_centres(np.arange(10.0), np.ones(10), np.array([4.9]))


def test_peak_centres_reject_a_boolean_peak_mask(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    mask = np.zeros(10, dtype=bool)
    mask[5] = True

    # ACT / ASSERT
    with pytest.raises(ValueError, match="integer"):
        extractor._measure_peak_centres(np.arange(10.0), np.ones(10), mask)


def test_peak_centres_accept_integral_float_peak_indices(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 100.0, sigma=2.0)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100.0]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.0, abs=0.1)]


def test_peak_centres_reject_coordinates_and_sky_of_different_lengths(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="same length"):
        extractor._measure_peak_centres(np.arange(10.0), np.ones(9), np.array([5]))


def test_peak_centres_skip_peak_indices_outside_the_spectrum(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 100.0, sigma=2.0)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([-1, 100, 200]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.0, abs=0.1)]


def test_peak_centres_keep_two_distinct_close_lines_apart(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 95.2, sigma=1.5) + _gaussian(pixels, 105.4, sigma=1.5, height=7.0)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([95, 105]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(95.2, abs=0.1), pytest.approx(105.4, abs=0.1)]


def test_peak_centres_measure_a_line_wide_relative_to_the_baseline_window(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = np.ones_like(pixels)
    sky[66:135] = 11.0

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(100.0, abs=1e-6)]


def test_peak_centres_measure_a_line_in_a_short_order(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(30.0)
    sky = 1.0 + _gaussian(pixels, 14.6, sigma=2.0)

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([15]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(14.6, abs=0.1)]


def test_peak_centres_drop_a_line_whose_half_maximum_crossing_falls_on_a_missing_sample(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sky = 1.0 + _gaussian(pixels, 100.0, sigma=2.0)
    # SAMPLE 97 IS THE FIRST BELOW HALF MAXIMUM ON THE BLUE SIDE
    sky[97] = np.nan

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100]))

    # ASSERT
    assert centres.size == 0


def test_peak_centres_use_the_half_maximum_midpoint_of_an_asymmetric_line(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    pixels = np.arange(200.0)
    sigma = np.where(pixels < 100.0, 2.0, 6.0)
    sky = 1.0 + 10.0 * np.exp(-0.5 * ((pixels - 100.0) / sigma) ** 2)
    halfWidthFactor = np.sqrt(2.0 * np.log(2.0))
    expected = 100.0 + 0.5 * (6.0 - 2.0) * halfWidthFactor

    # ACT
    centres = extractor._measure_peak_centres(pixels, sky, np.array([100]))

    # ASSERT
    assert centres.tolist() == [pytest.approx(expected, abs=0.1)]


def test_skyline_matching_and_clipped_shift_reject_outliers(log: object) -> None:
    extractor = _extractor(log)
    matchedPixels, matchedShifts = extractor._match_peaks_to_skylines(
        np.array([100.0, 200.0]),
        np.array([100.2, 199.8]),
        tolerance=0.5,
    )
    clippedWave, clippedShifts, medianShift, keptShifts = extractor._compute_clipped_shift(
        list(range(21)),
        [0.1] * 20 + [10.0],
    )

    assert matchedPixels == [100.2, 199.8]
    assert matchedShifts == pytest.approx([0.2, -0.2])
    assert clippedWave.tolist() == [20]
    assert clippedShifts.tolist() == [10.0]
    assert medianShift == pytest.approx(0.1)
    assert keptShifts.tolist() == pytest.approx([0.1] * 20)


def test_skyline_matching_keeps_only_the_nearest_of_two_peaks_near_one_catalogue_line(log: object) -> None:
    # ARRANGE: ONE CATALOGUE LINE WITH TWO PEAKS INSIDE THE TOLERANCE (THE DY-2731 X-SHOOTER VIS O2 B-BAND CASE)
    extractor = _extractor(log)

    # ACT
    matchedPixels, matchedShifts = extractor._match_peaks_to_skylines(
        np.array([686.340, 686.461]),
        np.array([686.397]),
        tolerance=0.5,
    )

    # ASSERT
    assert matchedPixels == [686.397]
    assert matchedShifts == pytest.approx([0.057])


def test_skyline_matching_pairs_each_peak_with_at_most_one_catalogue_line(log: object) -> None:
    # ARRANGE: ONE PEAK BETWEEN TWO CATALOGUE LINES PAIRS ONLY WITH ITS NEAREST
    extractor = _extractor(log)

    # ACT
    matchedPixels, matchedShifts = extractor._match_peaks_to_skylines(
        np.array([500.1]),
        np.array([500.0, 500.3]),
        tolerance=0.5,
    )

    # ASSERT
    assert matchedPixels == [500.0]
    assert matchedShifts == pytest.approx([-0.1])


def test_local_skylines_filters_wavelengths_and_projects_single_order(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor = _extractor(log)
    extractor.dispersionMap = "synthetic-dispersion-map.fits"
    extractor.arm = "NIR"
    extractor.skylinesDF = pd.DataFrame(
        {
            "WAVELENGTH": [499.0, 500.0, 501.0, 502.0],
            "ISOLATED": [True, False, True, True],
        }
    )
    received: dict[str, object] = {}

    def project_skylines(**kwargs: object) -> pd.DataFrame:
        received.update(kwargs)
        projected = kwargs["orderPixelTable"].copy()
        projected["fit_x"] = projected["wavelength"] - 400.0
        return projected

    import soxspipe.commonutils as commonutils

    monkeypatch.setattr(commonutils, "dispersion_map_to_pixel_arrays", project_skylines)

    allSkylines, allCalibration = extractor._get_local_skylines_for_order(500.0, 501.0, "all", "wavelength")
    orderSkylines, orderCalibration = extractor._get_local_skylines_for_order(500.0, 501.0, 12, "fit_x")

    assert allSkylines.tolist() == [500.0, 501.0]
    assert allCalibration.tolist() == [501.0]
    assert orderSkylines.tolist() == [100.0, 101.0]
    assert orderCalibration.tolist() == [101.0]
    assert received["dispersionMapPath"] == "synthetic-dispersion-map.fits"
    assert received["orderPixelTable"]["order"].tolist() == [12, 12]


def test_order_shift_qc_records_the_rounded_correction_in_nm_and_px(log: object) -> None:
    extractor = _extractor(log)
    extractor.recipeName = "soxs-stare"
    extractor.dateObs = "2026-09-10T12:00:00"
    extractor.qc = pd.DataFrame()

    extractor._record_order_shift_qc(12, 0.12349, -2.46981)

    assert extractor.qc.loc[0, "qc_name"] == "SKY SHIFT O12"
    assert extractor.qc.loc[0, "qc_value"] == pytest.approx(0.123)
    assert extractor.qc.loc[0, "qc_unit"] == "nm"
    assert extractor.qc.loc[1, "qc_name"] == "SKY SHIFT O12 PX"
    assert extractor.qc.loc[1, "qc_value"] == pytest.approx(-2.470)
    assert extractor.qc.loc[1, "qc_unit"] == "px"
    # NUMPY BOOL, NOT PYTHON BOOL, NOW THE COLUMN CARRIES A REAL BOOL DTYPE
    assert bool(extractor.qc.loc[0, "to_header"]) is True


def test_sky_peak_detection_retains_original_flux_and_peak_coordinates(
    log: object,
) -> None:
    extractor = _extractor(log)
    wavelength = pd.Series(np.arange(500.0, 521.0))
    sky = pd.Series(np.ones(21))
    sky.iloc[10] = 20.0
    objectFlux = pd.Series(np.arange(21.0))

    originalSky, normalisedSky, peaks, peakWavelengths, peakObjectFlux = extractor._detect_sky_peaks(
        wavelength, sky, objectFlux, sky.notna()
    )

    np.testing.assert_allclose(originalSky, sky)
    assert peaks.tolist() == [10]
    assert normalisedSky[10] > normalisedSky[0]
    assert peakWavelengths[10] == 510.0
    assert peakObjectFlux[10] == 10.0


def test_order_merge_resamples_nir_flux_and_preserves_variance(log: object) -> None:
    extractor = _extractor(log)
    extractor.arm = "NIR"
    extractor.kw = lambda key: key
    extractedOrders = pd.DataFrame(
        {
            "order": [10, 10, 10],
            "wavelengthMean": [1000.00, 1000.06, 1000.12],
            "pixelScaleNm": [0.06, 0.06, 0.06],
            "extractedFluxOptimal": [10.0, 16.0, 22.0],
            "extractedFluxBoxcar": [20.0, 30.0, 40.0],
            "extractedFluxBoxcarRobust": [20.0, 30.0, 40.0],
            "varianceSpectrum": [4.0, 4.0, 4.0],
            "skyFlux": [1.0, 2.0, 3.0],
        }
    )

    merged, joins = extractor.merge_extracted_orders(extractedOrders)

    np.testing.assert_allclose(merged["WAVE"].values.value, [1000.02, 1000.08])
    np.testing.assert_allclose(merged["FLUX_COUNTS"].values.value, [12.0, 18.0])
    np.testing.assert_allclose(merged["VARIANCE"].values.value, [4.0, 4.0])
    np.testing.assert_allclose(merged["SKY_COUNTS"].values.value, [4.0 / 3, 7.0 / 3])
    np.testing.assert_allclose(merged["SNR"].values.value, [6.0, 9.0])
    assert joins == {}


def test_order_merge_gives_nan_sky_counts_when_the_extraction_had_no_sky_frame(log: object) -> None:
    """A run with no sky model has NaN sky in the orders table, and the merge keeps it NaN rather than 0 (DY-1361)."""
    # ARRANGE
    extractor = _extractor(log)
    extractor.arm = "NIR"
    extractor.kw = lambda key: key
    extractedOrders = _merge_rows([(10, [1000.00, 1000.06, 1000.12], [12.0, 18.0, 24.0])], pixelScale=0.06)
    extractedOrders["skyFlux"] = np.nan

    # ACT
    merged, _ = extractor.merge_extracted_orders(extractedOrders)

    # ASSERT
    assert merged["SKY_COUNTS"].values.value.shape == (2,)
    assert np.isnan(merged["SKY_COUNTS"].values.value).all()


def test_order_merge_carries_no_sky_column_when_the_extractor_extracts_no_sky_model(log: object) -> None:
    """Nod and offset extractions difference two frames, so there is no sky model to carry (DY-1361)."""
    # ARRANGE
    extractor = _extractor(log)
    extractor.arm = "NIR"
    extractor.kw = lambda key: key
    extractor.carrySkyCounts = False
    extractedOrders = _merge_rows([(10, [1000.00, 1000.06, 1000.12], [12.0, 18.0, 24.0])], pixelScale=0.06)
    extractedOrders["skyFlux"] = 5.0

    # ACT
    merged, _ = extractor.merge_extracted_orders(extractedOrders)

    # ASSERT
    assert list(merged.columns) == ["WAVE", "FLUX_COUNTS", "VARIANCE", "SNR"]
    np.testing.assert_allclose(merged["FLUX_COUNTS"].values.value, [14.0, 20.0])


@pytest.mark.parametrize(("notFlattened", "hasDensity"), [("", False), ("_NOTFLAT", True)])
def test_order_merge_writes_flux_density_only_for_the_not_flattened_extraction(
    log: object, notFlattened: str, hasDensity: bool
) -> None:
    """The flat already divides out the pixel scale, so a flat-fielded spectrum has no flux density (DY-1622)."""
    # ARRANGE
    extractor = _extractor(log)
    extractor.arm = "NIR"
    extractor.kw = lambda key: key
    extractor.notFlattened = notFlattened
    extractedOrders = _merge_rows([(10, [1000.00, 1000.06, 1000.12], [12.0, 18.0, 24.0])], pixelScale=0.06)

    # ACT
    merged, _ = extractor.merge_extracted_orders(extractedOrders)

    # ASSERT: 12, 18 AND 24 ELECTRONS IN 0.06 NM PIXELS ARE 200, 300 AND 400 ELECTRONS PER NM, LINEARLY RESAMPLED
    # ONTO THE 1000.02 AND 1000.08 NM GRID POINTS: 200 + 100/3 AND 300 + 100/3
    assert ("FLUX_DENSITY_COUNTS" in merged.columns) is hasDensity
    if hasDensity:
        np.testing.assert_allclose(merged["FLUX_DENSITY_COUNTS"].values.value, [700.0 / 3, 1000.0 / 3], rtol=1e-6)


def test_flat_fielded_merge_matches_the_not_flattened_merge_without_the_flux_density(log: object) -> None:
    """The flux density is computed only for the not-flattened spectrum; every other merged column is the same for a
    flat-fielded spectrum of the same counts (DY-1719)."""
    # ARRANGE: TWO OVERLAPPING VIS ORDERS WITH A PIXEL SCALE THAT CHANGES ALONG EACH ORDER
    spec = [
        (1, [600.00, 600.03, 600.06, 600.09, 600.12], [12.0, 18.0, 24.0, 30.0, 36.0]),
        (4, [599.94, 599.97, 600.00, 600.03, 600.05], [5.0, 7.0, 9.0, 11.0, 13.0]),
    ]
    extractedOrders = _merge_rows(spec, pixelScale=0.03)
    extractedOrders["pixelScaleNm"] = np.linspace(0.02, 0.04, len(extractedOrders))
    merged = {}
    for notFlattened in ("", "_NOTFLAT"):
        extractor = _extractor(log)
        extractor.arm = "VIS"
        extractor.kw = lambda key: key
        extractor.notFlattened = notFlattened

        # ACT
        merged[notFlattened], _ = extractor.merge_extracted_orders(extractedOrders.copy())

    # ASSERT
    flat, notFlat = merged[""], merged["_NOTFLAT"]
    assert "FLUX_DENSITY_COUNTS" in notFlat.columns
    assert list(flat.columns) == ["WAVE", "FLUX_COUNTS", "VARIANCE", "SKY_COUNTS", "SNR"]
    for column in flat.columns:
        np.testing.assert_array_equal(flat[column].values, notFlat[column].values)


def test_merge_grid_keeps_bins_inside_the_range_at_both_ends() -> None:
    # 500.013 ROUNDS DOWN TO 500.02 ON THE 0.02 NM STEP AND 500.187 ROUNDS UP TO 500.20, BOTH OUTSIDE THE DATA
    grid = horne_extraction._resample_grid(500.013, 500.187, ratio=50.0)

    np.testing.assert_allclose(grid[[0, -1]], [500.02, 500.18])
    assert grid.min() >= 500.013
    assert grid.max() <= 500.187
    np.testing.assert_allclose(np.diff(grid), 0.02)


def test_merge_grid_includes_end_bins_that_sit_exactly_on_the_step() -> None:
    grid = horne_extraction._resample_grid(1000.02, 1000.14, ratio=1 / 0.06)

    assert grid[0] >= 1000.02
    assert grid[-1] <= 1000.14
    assert len(grid) == 3


def test_merge_grid_raises_when_no_step_multiple_lies_inside_the_range() -> None:
    with pytest.raises(ValueError, match="No output wavelength bin"):
        horne_extraction._resample_grid(500.003, 500.007, ratio=50.0)


def _merge_rows(spec: list[tuple[int, list[float], list[float]]], pixelScale: float) -> pd.DataFrame:
    """Build an extraction table from ``(order, wavelengths, fluxes)`` triples."""
    rows = []
    for order, wavelengths, fluxes in spec:
        for wavelength, flux in zip(wavelengths, fluxes, strict=True):
            rows.append(
                {
                    "order": order,
                    "wavelengthMean": wavelength,
                    "pixelScaleNm": pixelScale,
                    "extractedFluxOptimal": flux,
                    "extractedFluxBoxcar": flux,
                    "extractedFluxBoxcarRobust": flux,
                    "varianceSpectrum": 4.0,
                    "skyFlux": 1.0,
                }
            )
    return pd.DataFrame(rows)


# NIR AND UVB ORDERS RUN RED TO BLUE AS THE ORDER NUMBER RISES. THE JOIN VALUES AND MERGED OUTPUT WERE RECORDED FROM
# THE MERGE BEFORE IT STOPPED ASSUMING THAT, SO THEY PIN THESE ARMS TO THE EARLIER BEHAVIOUR. ONLY THE JOIN KEYS CHANGED
# FORMAT, FROM "1112" TO "11-12"
ASCENDING_MERGE_CASES = {
    "NIR": {
        "pixelScale": 0.06,
        "spec": [
            (11, [1000.0, 1002.0, 1004.0, 1006.0], [10.0, 20.0, 30.0, 40.0]),
            (12, [995.0, 997.0, 999.0, 1001.0, 1003.0], [50.0, 60.0, 70.0, 80.0, 90.0]),
            (13, [990.0, 992.0, 994.0, 996.0, 998.0], [110.0, 120.0, 130.0, 140.0, 150.0]),
        ],
        "joins": {"11-12": 1001.5, "12-13": 996.5},
        "length": 266,
        "waveEnds": (990.06, 1005.96),
        "fluxSum": 21605.102,
        "fluxEveryTenth": [
            110.3, 113.3, 116.3, 119.3, 122.3, 125.3, 128.3, 131.3, 134.3, 137.3, 135.2, 87.2, 61.3, 64.3,
            67.3, 70.3, 73.3, 76.3, 79.3, 52.4, 20.3, 23.3, 26.3, 29.3, 32.3, 35.3, 38.3,
        ],
    },
    "UVB": {
        "pixelScale": 0.02,
        "spec": [
            (20, [380.0, 380.5, 381.0, 381.5], [10.0, 20.0, 30.0, 40.0]),
            (21, [379.0, 379.5, 380.0, 380.5], [50.0, 60.0, 70.0, 80.0]),
            (22, [377.0, 378.0, 379.0], [110.0, 120.0, 130.0]),
        ],
        "joins": {"20-21": 363.5, "21-22": 379.0},
        "length": 226,
        "waveEnds": (377.0, 381.5),
        "fluxSum": 14200.0,
        "fluxEveryTenth": [
            110.0, 112.0, 114.0, 116.0, 118.0, 120.0, 106.0, 92.0, 78.0, 64.0, 50.0, 54.0, 58.0, 50.0,
            30.0, 10.0, 14.0, 18.0, 22.0, 26.0, 30.0, 34.0, 38.0,
        ],
    },
}  # fmt: skip


@pytest.mark.parametrize("arm", sorted(ASCENDING_MERGE_CASES))
def test_order_merge_keeps_the_joins_and_output_when_ascending_order_numbers_run_red_to_blue(
    log: object, arm: str
) -> None:
    case = ASCENDING_MERGE_CASES[arm]
    extractor = _extractor(log)
    extractor.arm = arm
    extractor.kw = lambda key: key

    merged, joins = extractor.merge_extracted_orders(_merge_rows(case["spec"], case["pixelScale"]))

    assert joins == pytest.approx(case["joins"])
    assert list(joins) == list(case["joins"])
    wave = merged["WAVE"].values.value
    flux = merged["FLUX_COUNTS"].values.value
    assert len(merged) == case["length"]
    np.testing.assert_allclose([wave[0], wave[-1]], case["waveEnds"])
    assert flux.sum() == pytest.approx(case["fluxSum"], rel=1e-6)
    np.testing.assert_allclose(flux[::10], case["fluxEveryTenth"], rtol=1e-5)


def _vis_trace_orders() -> pd.DataFrame:
    """VIS extraction table in trace numbers, where 1=r, 2=u, 3=g and 4=i."""
    starts = {4: 700.0, 1: 600.0, 3: 500.0, 2: 400.0}
    spec = [(order, [start + 0.02 * step for step in range(3)], [10.0] * 3) for order, start in starts.items()]
    return _merge_rows(spec, pixelScale=0.02).astype({"order": np.int16})


def _vis_extractor(log: object) -> horne_extraction:
    return soxs_merge_extractor(log, "VIS", {"ESO DET BINX": 1, "ESO DET BINY": 1})


def test_order_merge_joins_soxs_vis_orders_red_to_blue_under_their_trace_numbers(log: object) -> None:
    extractor = _vis_extractor(log)

    _, joins = extractor.merge_extracted_orders(_vis_trace_orders())

    # EACH JOIN IS SNAPPED TO A BIN EDGE, WITHIN HALF A BIN (ABOUT 0.02 NM) OF THE MIDPOINT OF THE OVERLAP
    assert list(joins) == ["4-1", "1-3", "3-2"]
    assert joins == pytest.approx({"4-1": 650.02, "1-3": 550.02, "3-2": 450.02}, abs=0.03)


def test_orders_red_to_blue_sorts_by_median_wavelength_whatever_the_numbering() -> None:
    table = _merge_rows(
        [(1, [600.0, 601.0], [1.0, 1.0]), (2, [400.0, 401.0], [1.0, 1.0]), (4, [700.0, 701.0], [1.0, 1.0])],
        pixelScale=0.02,
    )

    assert horne_extraction._orders_red_to_blue(table) == [4, 1, 2]


def test_orders_red_to_blue_drops_orders_whose_median_wavelength_is_nan() -> None:
    table = _merge_rows([(1, [600.0], [1.0]), (2, [400.0], [1.0]), (3, [np.nan], [1.0])], pixelScale=0.02)

    assert horne_extraction._orders_red_to_blue(table) == [1, 2]


def test_orders_red_to_blue_returns_an_empty_list_for_an_empty_table() -> None:
    table = _merge_rows([], pixelScale=0.02).reindex(columns=["order", "wavelengthMean"])

    assert horne_extraction._orders_red_to_blue(table) == []


def test_orders_red_to_blue_rejects_order_ids_that_are_not_whole_numbers() -> None:
    table = _merge_rows([(1.5, [600.0], [1.0]), (2.0, [400.0], [1.0])], pixelScale=0.02)

    with pytest.raises(ValueError, match="whole-number order"):
        horne_extraction._orders_red_to_blue(table)


def test_orders_red_to_blue_accepts_whole_number_float_order_ids() -> None:
    table = _merge_rows([(11.0, [600.0], [1.0]), (12.0, [400.0], [1.0])], pixelScale=0.02)

    assert horne_extraction._orders_red_to_blue(table) == [11, 12]


def test_order_merge_of_an_empty_table_fails_on_the_empty_wavelength_column_not_on_join_building(log: object) -> None:
    extractor = _vis_extractor(log)
    empty = _merge_rows([], pixelScale=0.02).reindex(columns=_merge_rows([(1, [1.0], [1.0])], 0.02).columns)

    with pytest.raises(ValueError, match="wavelengthMean"):
        extractor.merge_extracted_orders(empty)


def test_order_merge_leaves_the_callers_soxs_vis_order_column_untouched(log: object) -> None:
    extractor = _vis_extractor(log)
    extractedOrders = _vis_trace_orders()

    extractor.merge_extracted_orders(extractedOrders)

    assert extractedOrders["order"].dtype == np.int16
    assert extractedOrders.groupby("order")["wavelengthMean"].min().to_dict() == {
        1: 600.0,
        2: 400.0,
        3: 500.0,
        4: 700.0,
    }


def test_order_merge_helpers_weight_signal_and_choose_lower_residual(
    log: object,
) -> None:
    extractor = _extractor(log)
    overlap = pd.DataFrame(
        {
            "flux_resampled": [10.0, -4.0],
            "snr": [2.0, 1.0],
        }
    )

    weighted = extractor.weighted_average(overlap.copy())
    selected = extractor.residual_merge(overlap.copy())

    assert weighted.tolist() == pytest.approx([16.0 / 3.0, 16.0 / 3.0])
    assert selected.tolist() == pytest.approx([-4.0, -4.0])


def test_wavelength_tuning_shifts_only_the_orders_it_measures_and_leaves_vis_u_and_g_unshifted(
    log: object,
) -> None:
    extractor = _extractor(log)
    extractor.debug = False
    extraction = pd.DataFrame(
        {
            "order": [4, 1, 2, 3],
            "wavelengthMean": [750.0, 600.0, 400.0, 500.0],
            "pixelScaleNm": [0.1, 0.1, 0.1, 0.1],
        }
    )
    # ORDER 4 (i) IS MEASURED FIRST AND SHIFTS BY 0.1 NM IN EACH OF THREE ITERATIONS. ORDER 1 (r) FINDS NO SKYLINES.
    # ORDERS 2 AND 3 (u AND g) ARE NEVER MEASURED
    measuredShifts = iter([0.1, 0.1, 0.1, 0.0, 0.0, 0.0])
    recordedOrders: list[tuple[int, float]] = []

    extractor._extract_order_arrays = lambda order: (
        pd.Series([1.0]),
        pd.Series([1.0]),
        pd.Series([1.0]),
    )
    extractor._detect_sky_peaks = lambda *args: (
        np.array([1.0]),
        np.array([1.0]),
        np.array([0]),
        np.array([1.0]),
        np.array([1.0]),
    )
    extractor._get_local_skylines_for_order = lambda *args: (
        np.array([1.0]),
        np.array([1.0]),
    )
    extractor._match_peaks_to_skylines = lambda *args, **kwargs: ([1.0], [0.0])
    extractor._compute_clipped_shift = lambda *args: (
        np.array([]),
        np.array([]),
        next(measuredShifts),
        np.array([0.0, 0.0]),
    )
    extractor._record_order_shift_qc = lambda order, shift, shiftPx=None: recordedOrders.append((order, shift))
    extractor._record_order_source_qc = lambda *args, **kwargs: None
    extractor._record_flexure_qcs = lambda *args, **kwargs: None
    extractor._record_order_error_qc = lambda *args, **kwargs: None
    # A BRIGHT SKY, SO THE DY-1663 SKY-LINE SNR GATE PASSES
    extractor._order_sky_line_snrs = lambda *args: np.array([100.0, 100.0])
    extractor._record_line_snr_qc = lambda *args: None
    # NO u/g TRANSFER COEFFICIENTS, SO u AND g STAY UNSHIFTED
    extractor._signed_order_dispersions = lambda *args: {}
    extractor.detectorParams = {}
    extractor.inst = "soxs"
    # NO MAP FILE EXISTS, WHICH THE SOXS VIS PATH TOLERATES
    extractor.dispersionMap = "no-such-dispersion-map.fits"

    result = extractor.tune_wavelength_calibration_to_skylines(extraction, "VIS")

    shiftedByOrder = result.set_index("order")["wavelengthMean"].to_dict()
    assert shiftedByOrder == pytest.approx({4: 750.3, 1: 600.0, 2: 400.0, 3: 500.0})
    shiftMessages = [message for level, message in log.messages if "shift applied to order" in message]
    assert [message.split("shift applied to ")[1] for message in shiftMessages] == [
        "order 1 (r)",
        "order 2 (u)",
        "order 3 (g)",
        "order 4 (i)",
    ]
    assert recordedOrders == [(1, pytest.approx(0.0)), (2, 0.0), (3, 0.0), (4, pytest.approx(0.3))]


def test_compute_extractions_returns_sorted_optimal_and_boxcar_spectra() -> None:
    crossDispersionSlices = pd.DataFrame(
        {
            "pixelScaleNm": [1.0, 1.0, 1.0],
        }
    )
    rectifiedImages = {
        "fluxRaw": np.array([[2.0, 4.0, 6.0], [4.0, 6.0, 8.0]]),
        "objectProfile": np.full((2, 3), 0.5),
        "variance": np.ones((2, 3)),
        "mask": np.zeros((2, 3), dtype=bool),
        "wavelength": np.array([[502.0, 501.0, 500.0], [502.0, 501.0, 500.0]]),
        "fluxSky": np.full((2, 3), 2.0),
    }

    result, _ = compute_extractions(crossDispersionSlices, rectifiedImages, order=10)

    assert result["wavelengthMean"].tolist() == [500.0, 501.0, 502.0]
    assert result["extractedFluxOptimal"].tolist() == [14.0, 10.0, 6.0]
    assert result["extractedFluxBoxcar"].tolist() == [14.0, 10.0, 6.0]
    assert result["skyFlux"].tolist() == [2.0, 2.0, 2.0]
    np.testing.assert_allclose(result["varianceSpectrum"], 2.0)


def _boxcar_images() -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Build four slices (one at zero wavelength, one with a masked pixel) and an order with no object profile."""
    wavelengths = np.array([503.0, 501.0, -1.0, 502.0])
    amplitudes = np.array([40.0, 80.0, 20.0, 60.0])
    mask = np.zeros((3, 4), dtype=bool)
    mask[0, 1] = True
    images = {
        "fluxRaw": np.tile(np.array([[0.25], [0.5], [0.25]]), (1, 4)) * amplitudes,
        "fluxSky": np.tile(np.array([1.0, 2.0, 3.0, 4.0]), (3, 1)),
        "variance": np.full((3, 4), 4.0),
        "wavelength": np.tile(wavelengths, (3, 1)),
        "mask": mask,
    }
    slices = pd.DataFrame({"order": np.full(4, 12), "pixelScaleNm": np.full(4, 0.1)})
    return slices, images


def test_compute_boxcar_extractions_sums_flux_and_variance_over_the_unmasked_pixels() -> None:
    slices, images = _boxcar_images()

    result = compute_boxcar_extractions(slices, images)

    np.testing.assert_array_equal(result["wavelengthMean"], [501.0, 502.0, 503.0])
    np.testing.assert_allclose(result["extractedFluxBoxcar"], [80.0, 60.0, 40.0])
    np.testing.assert_allclose(result["extractedFluxBoxcarRobust"], [60.0, 60.0, 40.0])
    np.testing.assert_allclose(result["varianceSpectrum"], [8.0, 12.0, 12.0])
    np.testing.assert_allclose(result["skyFlux"], [2.0, 4.0, 1.0])


def test_compute_boxcar_extractions_reports_the_robust_boxcar_as_the_optimal_flux_with_its_snr() -> None:
    slices, images = _boxcar_images()

    result = compute_boxcar_extractions(slices, images)

    np.testing.assert_array_equal(result["extractedFluxOptimal"], result["extractedFluxBoxcarRobust"])
    np.testing.assert_allclose(result["snr"], [60.0 / np.sqrt(8.0), 60.0 / np.sqrt(12.0), 40.0 / np.sqrt(12.0)])


def test_compute_boxcar_extractions_drops_a_slice_whose_pixels_are_all_masked() -> None:
    slices, images = _boxcar_images()
    images["mask"][:, 3] = True

    result = compute_boxcar_extractions(slices, images)

    np.testing.assert_array_equal(result["wavelengthMean"], [501.0, 503.0])
    assert not result[["extractedFluxOptimal", "varianceSpectrum", "snr"]].isna().any().any()


def test_compute_extractions_keeps_its_columns_and_values_after_sharing_the_sort_and_drop_tail() -> None:
    slices, images = _boxcar_images()
    images["objectProfile"] = np.tile(np.array([[0.25], [0.5], [0.25]]), (1, 4))

    result, _ = compute_extractions(slices, images, order=12)

    assert result.columns.tolist() == [
        "order",
        "pixelScaleNm",
        "wavelengthMean",
        "varianceSpectrum",
        "extractedFluxOptimal",
        "extractedFluxBoxcar",
        "skyFlux",
        "extractedFluxBoxcarRobust",
        "snr",
        "qual",
        "maskedWeightShare",
        "clipRejectedWeightShare",
    ]
    np.testing.assert_array_equal(result["wavelengthMean"], [501.0, 502.0, 503.0])
    np.testing.assert_allclose(result["extractedFluxOptimal"], [80.0, 60.0, 40.0])
    np.testing.assert_allclose(result["varianceSpectrum"], [12.8, 32.0 / 3.0, 32.0 / 3.0])


def test_compute_extractions_leaves_the_callers_slices_frame_untouched() -> None:
    slices, images = _boxcar_images()
    images["objectProfile"] = np.tile(np.array([[0.25], [0.5], [0.25]]), (1, 4))
    before = slices.copy(deep=True)

    result, _ = compute_extractions(slices, images, order=12)

    pd.testing.assert_frame_equal(slices, before)
    assert result.index.tolist() == [1, 3, 0]
    np.testing.assert_array_equal(result["wavelengthMean"], [501.0, 502.0, 503.0])
    np.testing.assert_allclose(result["extractedFluxOptimal"], [80.0, 60.0, 40.0])


def test_compute_boxcar_extractions_leaves_the_callers_slices_frame_untouched() -> None:
    slices, images = _boxcar_images()
    before = slices.copy(deep=True)

    result = compute_boxcar_extractions(slices, images)

    pd.testing.assert_frame_equal(slices, before)
    assert result.index.tolist() == [1, 3, 0]


def test_sort_and_clean_extractions_returns_a_filtered_sorted_copy_and_leaves_its_input_untouched() -> None:
    columns = ["pixelScaleNm", "extractedFluxOptimal", "snr", "varianceSpectrum", "extractedFluxBoxcarRobust"]
    slices = pd.DataFrame({"wavelengthMean": [503.0, 0.0, 501.0, 502.0, 504.0]})
    for column in columns:
        slices[column] = 1.0
    slices.loc[4, "snr"] = np.nan
    before = slices.copy(deep=True)

    result = _sort_and_clean_extractions(slices)

    pd.testing.assert_frame_equal(slices, before)
    assert result.index.tolist() == [2, 3, 0]
    np.testing.assert_array_equal(result["wavelengthMean"], [501.0, 502.0, 503.0])


def test_mask_generation_calculates_pixel_scale_and_propagates_bad_pixels() -> None:
    slices = pd.DataFrame(index=range(3))
    images = {
        "bpMask": np.array([[False, True, False], [False, False, False]]),
        "fluxRaw": np.ones((2, 3)),
        "wavelength": np.array([[500.0, 501.0, 502.0], [500.0, 501.0, 502.0]]),
    }

    resultSlices, resultImages = generate_masks(slices, images)

    np.testing.assert_allclose(resultSlices["pixelScaleNm"], [np.nan, 1.0, np.nan], equal_nan=True)
    assert resultImages["mask"].tolist() == [
        [False, True, False],
        [False, False, False],
    ]
    assert resultSlices.loc[1, "mask"].tolist() == [True, False]


def test_profile_fitting_normalises_a_symmetric_slit_profile() -> None:
    slices = pd.DataFrame(index=range(5))
    images = {
        "fluxRaw": np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 3.0, 4.0, 5.0]]),
        "mask": np.zeros((2, 5), dtype=bool),
    }

    resultSlices, resultImages, _ = fit_object_profile(
        slices,
        images,
        slitHalfLength=1,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        hornePolyOrder=0,
        axisB="x",
        order=10,
        debug=False,
        plt=None,
    )

    np.testing.assert_allclose(resultImages["objectProfile"], 0.5)
    np.testing.assert_allclose(np.stack(resultSlices["objectProfile"]), 0.5)


def _fit_profile(images: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Fit a constant-in-dispersion object profile to rectified order images."""
    slices = pd.DataFrame(index=range(images["fluxRaw"].shape[1]))
    _, fitted, _ = fit_object_profile(
        slices,
        images,
        slitHalfLength=images["fluxRaw"].shape[0] // 2,
        clippingSigma=3.0,
        clippingIterationLimit=5,
        hornePolyOrder=0,
        axisB="x",
        order=10,
        debug=False,
        plt=None,
    )
    return fitted


def _edge_order_images(
    onOrderColumns: int, columns: int = 40, rows: int = 13, offOrderRows: int = 7
) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """Build an order whose Gaussian object leaves the order after `onOrderColumns`.

    Returns the rectified images and the true on-slit flux per column.
    """
    rowIndex = np.arange(rows)[:, np.newaxis]
    shape = np.exp(-0.5 * ((rowIndex - 3.0) / 1.5) ** 2)
    columnFlux = 1000.0 + 10.0 * np.arange(columns)
    flux = shape * columnFlux[np.newaxis, :]
    offOrder = np.zeros((rows, columns), dtype=bool)
    offOrder[:offOrderRows, onOrderColumns:] = True
    flux[offOrder] = np.nan
    visibleFlux = shape[offOrderRows:, 0].sum() * columnFlux
    images = {
        "fluxRaw": flux,
        "mask": offOrder.copy(),
        "variance": np.where(offOrder, 1e12, 1.0),
        "wavelength": np.tile(np.arange(columns, dtype=float) + 500.0, (rows, 1)),
    }
    return images, visibleFlux


def test_profile_fitting_excludes_off_order_pixels_from_the_extracted_flux() -> None:
    images, visibleFlux = _edge_order_images(onOrderColumns=2)
    slices = pd.DataFrame({"pixelScaleNm": np.ones(40)})

    fitted = _fit_profile(images)
    result, _ = compute_extractions(slices, fitted, order=10)

    edgeColumns = result["wavelengthMean"] >= 502.0
    assert edgeColumns.sum() == 38
    assert np.isfinite(result["extractedFluxOptimal"]).all()
    np.testing.assert_allclose(
        result.loc[edgeColumns, "extractedFluxOptimal"],
        visibleFlux[2:],
        rtol=1e-2,
    )


def test_profile_fitting_gives_zero_weight_to_off_order_pixels() -> None:
    images, _ = _edge_order_images(onOrderColumns=2)

    fitted = _fit_profile(images)

    assert (fitted["objectProfile"][images["mask"]] == 0).all()
    np.testing.assert_allclose(fitted["objectProfile"].sum(axis=0), 1.0)


def test_profile_fitting_drops_a_column_with_no_on_order_pixels() -> None:
    images, _ = _edge_order_images(onOrderColumns=2, offOrderRows=13)
    slices = pd.DataFrame({"pixelScaleNm": np.ones(40)})

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fitted = _fit_profile(images)
    result, _ = compute_extractions(slices, fitted, order=10)

    assert np.isnan(fitted["objectProfile"][:, 2:]).all()
    assert result["wavelengthMean"].tolist() == [500.0, 501.0]


def test_profile_fitting_keeps_weight_on_a_masked_pixel_with_finite_flux() -> None:
    rowIndex = np.arange(7)[:, np.newaxis]
    shape = np.exp(-0.5 * ((rowIndex - 3.0) / 1.0) ** 2)
    flux = shape * (100.0 + np.arange(10.0))[np.newaxis, :]
    mask = np.zeros(flux.shape, dtype=bool)
    mask[3, 4] = True
    images = {"fluxRaw": flux, "mask": mask}

    fitted = _fit_profile(images)

    profile = fitted["objectProfile"]
    assert profile[3, 4] > 0
    assert profile[3, 4] == pytest.approx(profile[3, 5])
    np.testing.assert_allclose(profile.sum(axis=0), 1.0)


def _centred_window_images(
    rows: int = 13, columns: int = 80, crhPixels: tuple[tuple[int, int], ...] = ()
) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """Build a well-sampled, centred Gaussian object window with masked cosmic-ray hits.

    Returns the rectified images and the true normalised cross-slit profile.
    """
    rowIndex = np.arange(rows)[:, np.newaxis]
    shape = np.exp(-0.5 * ((rowIndex - rows // 2) / 1.5) ** 2)
    flux = shape * (1000.0 + 5.0 * np.arange(columns))[np.newaxis, :]
    mask = np.zeros((rows, columns), dtype=bool)
    for row, column in crhPixels:
        mask[row, column] = True
        flux[row, column] *= 50.0
    return {"fluxRaw": flux, "mask": mask}, shape[:, 0] / shape[:, 0].sum()


def test_profile_fitting_keeps_weight_on_isolated_cosmic_ray_pixels_in_a_centred_window() -> None:
    crhPixels = ((6, 10), (5, 30), (7, 31), (6, 55), (8, 70))
    images, truth = _centred_window_images(crhPixels=crhPixels)

    fitted = _fit_profile(images)

    profile = fitted["objectProfile"]
    for row, column in crhPixels:
        assert profile[row, column] > 0
        assert profile[row, column] == pytest.approx(truth[row], rel=5e-2)
    np.testing.assert_allclose(profile.sum(axis=0), 1.0)
    np.testing.assert_allclose(profile, np.tile(truth[:, np.newaxis], (1, 80)), rtol=5e-2, atol=1e-3)


def _slit_edge_images(
    columns: int = 80, rows: int = 13, offOrderRows: int = 4, sparseRows: tuple[int, ...] = (4, 5, 6)
) -> dict[str, np.ndarray]:
    """Build a window whose object sits on the slit edge.

    The top rows are off the order (NaN). The next rows are finite but masked, apart from
    one usable pixel in ten (none at either end), as order-edge flat flags leave them.
    """
    rowIndex = np.arange(rows)[:, np.newaxis]
    shape = np.exp(-0.5 * ((rowIndex - 5.0) / 1.5) ** 2)
    flux = shape * (1000.0 + 5.0 * np.arange(columns))[np.newaxis, :]
    mask = np.zeros((rows, columns), dtype=bool)
    mask[:offOrderRows, :] = True
    flux[:offOrderRows, :] = np.nan
    for row in sparseRows:
        mask[row, :] = np.arange(columns) % 10 != 5
    return {"fluxRaw": flux, "mask": mask}


def test_profile_fitting_gives_no_weight_to_masked_pixels_in_rows_with_sparse_support() -> None:
    images = _slit_edge_images()

    fitted = _fit_profile(images)

    profile = fitted["objectProfile"]
    assert (profile[:4, :] == 0).all()
    assert (profile[images["mask"]] == 0).all()
    assert (profile[~images["mask"]] > 0).all()
    np.testing.assert_allclose(profile.sum(axis=0), 1.0)


def test_unsupported_pixel_mask_flags_off_order_and_masked_pixels_in_sparse_rows_only() -> None:
    images = _slit_edge_images()
    images["mask"][9, 20] = True

    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    assert unsupported[:4, :].all()
    assert unsupported[4:7, :][images["mask"][4:7, :]].all()
    assert not unsupported[9, 20]
    assert not unsupported[~images["mask"]].any()


def test_slit_edge_truncated_columns_flags_an_object_cut_off_by_the_slit_edge() -> None:
    images = _slit_edge_images()
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    truncated = _slit_edge_truncated_columns(images["fluxRaw"], images["mask"], unsupported)

    assert truncated.shape == (80,)
    assert truncated.all()


def test_slit_edge_truncated_columns_ignores_a_centred_object_with_off_order_edge_rows() -> None:
    images, _ = _centred_window_images()
    images["fluxRaw"][:2, :] = np.nan
    images["mask"][:2, :] = True
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    truncated = _slit_edge_truncated_columns(images["fluxRaw"], images["mask"], unsupported)

    assert unsupported[:2, :].all()
    assert not truncated.any()


def test_slit_edge_truncated_columns_ignores_isolated_cosmic_rays() -> None:
    images, _ = _centred_window_images(crhPixels=((6, 10), (2, 30), (11, 31)))
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    truncated = _slit_edge_truncated_columns(images["fluxRaw"], images["mask"], unsupported)

    assert not unsupported.any()
    assert not truncated.any()


def test_slit_edge_truncated_columns_flags_the_bottom_edge_and_skips_fully_unsupported_columns() -> None:
    images = _slit_edge_images()
    images["fluxRaw"] = images["fluxRaw"][::-1].copy()
    images["mask"] = images["mask"][::-1].copy()
    images["fluxRaw"][:, 7] = np.nan
    images["mask"][:, 7] = True
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    truncated = _slit_edge_truncated_columns(images["fluxRaw"], images["mask"], unsupported)

    assert not truncated[7]
    assert np.delete(truncated, 7).all()


@pytest.mark.parametrize("flipRows", [False, True], ids=["top-edge", "bottom-edge"])
def test_slit_edge_truncated_columns_looks_past_a_cosmic_ray_on_the_row_next_to_the_slit_edge(flipRows: bool) -> None:
    images = _slit_edge_images(sparseRows=())
    images["mask"][4, 30] = True
    if flipRows:
        images = {key: value[::-1].copy() for key, value in images.items()}
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])

    truncated = _slit_edge_truncated_columns(images["fluxRaw"], images["mask"], unsupported)

    assert not unsupported[4 if not flipRows else 8, 30]
    assert truncated[30]
    assert truncated.all()


def test_profile_fitting_is_unchanged_when_every_pixel_is_on_order() -> None:
    rowFractions = np.array([[0.25], [0.5], [0.25]])
    images = {
        "fluxRaw": rowFractions * (10.0 + np.arange(6.0))[np.newaxis, :],
        "mask": np.zeros((3, 6), dtype=bool),
    }

    fitted = _fit_profile(images)

    np.testing.assert_allclose(fitted["objectProfile"], np.tile(rowFractions, (1, 6)))


def test_single_order_extraction_returns_sorted_science_columns(log: object) -> None:
    slices = pd.DataFrame({"order": [10] * 5})
    images = {
        "bpMask": np.zeros((2, 5), dtype=bool),
        "fluxRaw": np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 3.0, 4.0, 5.0]]),
        "variance": np.ones((2, 5)),
        "wavelength": np.array([[504.0, 503.0, 502.0, 501.0, 500.0], [504.0, 503.0, 502.0, 501.0, 500.0]]),
    }

    result = extract_single_order(
        (slices, images),
        log,
        slitHalfLength=1,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
    ).extractions

    assert result is not None
    assert result.columns.tolist() == [
        "order",
        "wavelengthMean",
        "pixelScaleNm",
        "varianceSpectrum",
        "snr",
        "extractedFluxOptimal",
        "extractedFluxBoxcar",
        "extractedFluxBoxcarRobust",
        "skyFlux",
        "slitEdgeTruncated",
        "qual",
        "maskedWeightShare",
        "clipRejectedWeightShare",
    ]
    assert result["slitEdgeTruncated"].tolist() == [False, False, False]
    assert result["wavelengthMean"].tolist() == [501.0, 502.0, 503.0]
    assert result["extractedFluxOptimal"].tolist() == [8.0, 6.0, 4.0]
    np.testing.assert_allclose(result["varianceSpectrum"], 2.0)
    assert result["skyFlux"].isna().all()


def _boxcar_only_order(log: object) -> pd.DataFrame | None:
    """Run a boxcar-only extraction of a 2 x 5 order whose profile fit would fail if it were called."""
    slices = pd.DataFrame({"order": [10] * 5})
    images = {
        "bpMask": np.zeros((2, 5), dtype=bool),
        "fluxRaw": np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 3.0, 4.0, 5.0]]),
        "variance": np.ones((2, 5)),
        "wavelength": np.array([[504.0, 503.0, 502.0, 501.0, 500.0], [504.0, 503.0, 502.0, 501.0, 500.0]]),
    }
    return extract_single_order(
        (slices, images),
        log,
        slitHalfLength=1,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        boxcarOnly=True,
    ).extractions


def test_boxcar_only_order_extraction_returns_the_robust_boxcar_in_the_science_columns(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    horneModule = importlib.import_module("soxspipe.commonutils.horne_extraction")

    def fail_if_called(*args: object, **kwargs: object) -> None:
        raise AssertionError("the object profile must not be fitted in a boxcar-only extraction")

    monkeypatch.setattr(horneModule, "fit_object_profile", fail_if_called)

    result = _boxcar_only_order(log)

    assert result is not None
    assert result["wavelengthMean"].tolist() == [501.0, 502.0, 503.0]
    assert result["extractedFluxOptimal"].tolist() == [8.0, 6.0, 4.0]
    assert result["extractedFluxBoxcarRobust"].tolist() == [8.0, 6.0, 4.0]
    np.testing.assert_allclose(result["varianceSpectrum"], 2.0)
    np.testing.assert_allclose(result["snr"], result["extractedFluxOptimal"] / np.sqrt(2.0))
    assert result["slitEdgeTruncated"].tolist() == [False, False, False]
    assert result["skyFlux"].isna().all()


def test_single_order_extraction_marks_slices_where_the_object_spills_over_the_slit_edge(
    log: object,
) -> None:
    images = _slit_edge_images(columns=80)
    bpMask = images["mask"].astype(int)
    bpMask[:4, :] = 0
    images["fluxRaw"][:4, :] = np.nan
    images.update(
        {
            "bpMask": bpMask,
            "variance": np.ones((13, 80)),
            "wavelength": np.tile(600.0 - 0.1 * np.arange(80), (13, 1)),
        }
    )
    slices = pd.DataFrame({"order": [10] * 80})

    result = extract_single_order(
        (slices, images),
        log,
        slitHalfLength=6,
        clippingSigma=3.0,
        clippingIterationLimit=5,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
    ).extractions

    assert result is not None
    assert result["slitEdgeTruncated"].dtype == bool
    assert result["slitEdgeTruncated"].mean() > 0.9


def _order_extraction(order: int, truncatedFraction: float, columns: int = 10, wlStart: float = 500.0) -> pd.DataFrame:
    """Build an order's extraction frame with the given share of slit-edge-truncated slices."""
    truncatedCount = round(truncatedFraction * columns)
    return pd.DataFrame(
        {
            "order": [order] * columns,
            "wavelengthMean": wlStart + np.arange(columns, dtype=float),
            "slitEdgeTruncated": [True] * truncatedCount + [False] * (columns - truncatedCount),
        }
    )


def _spill_extractor(log: object, notFlattened: str = "", qc: object = None) -> horne_extraction:
    extractor = _extractor(log)
    extractor.notFlattened = notFlattened
    extractor.qc = pd.DataFrame() if qc is None else qc
    extractor.recipeName = "soxs-stare"
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.arm = "NIR"
    return extractor


def test_slit_edge_summary_records_spilled_orders_logs_one_error_and_adds_the_qc_row(log: object) -> None:
    extractor = _spill_extractor(log)
    extractions = [
        _order_extraction(11, 0.9, wlStart=538.04),
        _order_extraction(12, 0.1, wlStart=600.0),
        _order_extraction(13, 1.0, wlStart=671.0),
    ]

    cleaned = extractor._summarise_slit_edge_spill(extractions)

    assert [o[0] for o in extractor.slitEdgeOrders] == [11, 13]
    assert extractor.slitEdgeOrders[0] == (11, 538.04, 547.04, pytest.approx(0.9))
    assert extractor.slitEdgeOrders[1][3] == pytest.approx(1.0)
    assert len(cleaned) == len(extractions)
    assert all("slitEdgeTruncated" not in e.columns for e in cleaned)
    errors = [message for level, message in log.messages if level == "error"]
    assert len(errors) == 1
    assert "slit edge" in errors[0]
    assert "538.0-547.0 nm" in errors[0]
    assert "671.0-680.0 nm" in errors[0]
    assert "90%" in errors[0]
    assert "unreliable" in errors[0]
    row = extractor.qc.iloc[0]
    assert (row["qc_name"], row["qc_value"]) == ("N ORDERS SLIT EDGE", 2)
    assert row["qc_comment"] == "Number of orders where the object spills over the slit edge"


def test_slit_edge_summary_names_soxs_vis_orders_by_trace_number_and_band(log: object) -> None:
    extractor = _spill_extractor(log)
    extractor.arm = "VIS"
    extractions = [_order_extraction(1, 1.0, wlStart=538.0), _order_extraction(4, 1.0, wlStart=671.0)]

    extractor._summarise_slit_edge_spill(extractions)

    assert [o[0] for o in extractor.slitEdgeOrders] == [1, 4]
    errors = [message for level, message in log.messages if level == "error"]
    assert "order(s) 1 (r, 538.0-547.0 nm" in errors[0]
    assert "4 (i, 671.0-680.0 nm" in errors[0]


def test_slit_edge_summary_reports_a_clean_extraction_with_a_zero_count_and_no_error(log: object) -> None:
    extractor = _spill_extractor(log)
    extractions = [_order_extraction(11, 0.2), _order_extraction(12, 0.0)]

    extractor._summarise_slit_edge_spill(extractions)

    assert extractor.slitEdgeOrders == []
    assert [level for level, _ in log.messages if level == "error"] == []
    assert extractor.qc["qc_value"].tolist() == [0]


def test_slit_edge_summary_stays_silent_for_the_unflattened_re_extraction(log: object) -> None:
    extractor = _spill_extractor(log, notFlattened="_NOTFLAT")

    extractor._summarise_slit_edge_spill([_order_extraction(11, 1.0)])

    assert [o[0] for o in extractor.slitEdgeOrders] == [11]
    assert [level for level, _ in log.messages if level == "error"] == []
    assert extractor.qc.empty


def test_slit_edge_summary_leaves_a_missing_qc_table_alone(log: object) -> None:
    extractor = _spill_extractor(log, qc=False)

    extractor._summarise_slit_edge_spill([_order_extraction(11, 1.0)])

    assert extractor.qc is False
    assert len([level for level, _ in log.messages if level == "error"]) == 1


def test_extract_reports_slit_edge_spill_from_the_per_order_extractions(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extraction["slitEdgeTruncated"] = True

    qc, _, _, _, _ = extractor.extract()

    assert extractor.slitEdgeOrders == [(10, 500.0, 502.0, 1.0)]
    assert qc.loc[qc["qc_name"] == "N ORDERS SLIT EDGE", "qc_value"].tolist() == [1]
    assert len([level for level, _ in log.messages if level == "error"]) == 1


def test_extraction_notes_is_empty_when_the_log_is_not_a_collector(log: object) -> None:
    extractor = _extractor(log)

    assert extractor.extractionNotes == []


def test_extraction_notes_returns_what_the_collecting_log_recorded(log: object) -> None:
    extractor = _extractor(extraction_note_logger(log))
    extractor.log.warning("careful")

    assert extractor.extractionNotes == [("WARNING", "careful")]


def test_constructor_hands_the_collecting_log_to_the_helpers_it_builds(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Warnings raised in the trace detector must reach the extractor's notes."""
    extractor, captured = _construct_extractor(
        log,
        monkeypatch,
        headerOverrides={},
        recipeName="soxs-stare",
        locationSetIndex=1,
    )

    assert isinstance(extractor.log, extraction_note_logger)
    assert captured["log"] is extractor.log
    captured["log"].warning("from the detector")
    assert extractor.extractionNotes == [("WARNING", "from the detector")]
    assert ("info", "from the detector") in log.messages


def _plot_ready_extractor(log: object, tmp_path: Path) -> horne_extraction:
    extractor = _extractor(log)
    extractor.recipeName = "soxs-stare"
    extractor.arm = "VIS"
    extractor.settings = {"PAE": False}
    extractor.skylinesDF = pd.DataFrame({"WAVELENGTH": [510.0], "FLUX": [3.0]})
    extractor.filenameTemplate = "SYNTHETIC.fits"
    extractor.noddingSequence = ""
    extractor.notFlattened = ""
    extractor.qcDir = str(tmp_path)
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.products = product_table().iloc[0:0]
    return extractor


def _plot_order(order: int, wavelengths: object = None) -> pd.DataFrame:
    wave = np.linspace(500.0, 523.0, 24) if wavelengths is None else wavelengths
    return pd.DataFrame(
        {
            "order": [order] * 24,
            "wavelengthMean": wave,
            "extractedFluxOptimal": np.linspace(2.0, 4.0, 24),
            "extractedFluxBoxcarRobust": np.linspace(1.0, 3.0, 24),
            "varianceSpectrum": np.ones(24),
            "skyFlux": np.linspace(0.2, 0.5, 24),
            "snr": np.linspace(3.0, 6.0, 24),
        }
    )


def test_per_order_plot_carries_the_skipped_order_warning_as_a_note(log: object, tmp_path: Path, monkeypatch) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: [text.get_text() for text in figure.texts])
    extractor = _plot_ready_extractor(extraction_note_logger(log), tmp_path)
    unplottable = _plot_order(11, wavelengths=pd.Series([1.0, "x"] * 12, dtype=object))

    extractor.plot_extracted_spectrum_qc([_plot_order(10), unplottable])

    assert probes == [["WARNING: Order skipped: 11"]]


def test_per_order_plot_names_a_skipped_soxs_vis_order_by_trace_number_and_band(
    log: object, tmp_path: Path, monkeypatch
) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: [text.get_text() for text in figure.texts])
    extractor = _plot_ready_extractor(extraction_note_logger(log), tmp_path)
    unplottable = _plot_order(1, wavelengths=pd.Series([1.0, "x"] * 12, dtype=object))

    extractor.plot_extracted_spectrum_qc([_plot_order(4), unplottable])

    assert probes == [["WARNING: Order skipped: 1 (r)"]]


def test_per_order_plot_labels_soxs_vis_orders_by_trace_number_and_band(
    log: object, tmp_path: Path, monkeypatch
) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: [text.get_text() for text in figure.axes[0].texts])
    extractor = _plot_ready_extractor(log, tmp_path)

    extractor.plot_extracted_spectrum_qc([_plot_order(1), _plot_order(4, wavelengths=np.linspace(700.0, 723.0, 24))])

    assert probes == [["1 (r)", "4 (i)"]]


def _top_row_legend_texts(figure: object) -> list[str]:
    return [text.get_text() for text in figure.axes[0].get_legend().get_texts()]


def _top_legend_panel_labels_and_figure_texts(figure: object) -> dict[str, list]:
    return {
        "legend": _top_row_legend_texts(figure),
        "ylabels": [axis.get_ylabel() for axis in figure.axes],
        "texts": list(figure.texts),
    }


# ONE RENDER PER CASE CARRIES THE CHECKS OF THE LEGEND, THE PANELS AND THE FIGURE TEXT, WHICH FORMER TESTS MADE ON
# IDENTICAL RENDERS (DY-2637)


def test_per_order_plot_with_a_trace_labels_optimal_extraction_keeps_the_boxcar_panel_and_works_with_a_plain_log(
    log: object, tmp_path: Path, monkeypatch
) -> None:
    probes = probe_on_savefig(monkeypatch, _top_legend_panel_labels_and_figure_texts)
    # THE LOG IS NOT A NOTE COLLECTOR
    extractor = _plot_ready_extractor(log, tmp_path)
    extractor.traceFallback = False

    extractor.plot_extracted_spectrum_qc([_plot_order(10)])

    assert len(probes) == 1
    assert probes[0]["legend"] == ["Optimal Extraction", EXTRACTION_ERROR_LABEL]
    assert len(probes[0]["ylabels"]) == 4
    assert "boxcar flux ($e^{-}$)" in probes[0]["ylabels"]
    assert probes[0]["texts"] == []


def test_per_order_plot_without_a_trace_labels_a_boxcar_and_drops_the_duplicate_boxcar_panel(
    log: object, tmp_path: Path, monkeypatch
) -> None:
    probes = probe_on_savefig(monkeypatch, _top_legend_panel_labels_and_figure_texts)
    extractor = _plot_ready_extractor(log, tmp_path)
    extractor.traceFallback = True

    extractor.plot_extracted_spectrum_qc([_plot_order(10)])

    assert len(probes) == 1
    assert probes[0]["legend"] == ["Robust Boxcar Extraction (no object trace)", EXTRACTION_ERROR_LABEL]
    assert len(probes[0]["ylabels"]) == 3
    assert "boxcar flux ($e^{-}$)" not in probes[0]["ylabels"]


def test_per_order_plot_labels_other_arm_orders_by_number_only(log: object, tmp_path: Path, monkeypatch) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: [text.get_text() for text in figure.axes[0].texts])
    extractor = _plot_ready_extractor(log, tmp_path)
    extractor.arm = "NIR"

    extractor.plot_extracted_spectrum_qc([_plot_order(11)])

    assert probes == [["11"]]


def test_per_order_plot_carries_the_slit_edge_spill_error_as_a_note(log: object, tmp_path: Path, monkeypatch) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: [text.get_text() for text in figure.texts])
    extractor = _plot_ready_extractor(extraction_note_logger(log), tmp_path)
    extractor.qc = False
    extractor._summarise_slit_edge_spill([_order_extraction(11, 1.0, wlStart=538.04)])

    extractor.plot_extracted_spectrum_qc([_plot_order(10)])

    assert len(probes) == 1
    assert len(probes[0]) == 1
    assert probes[0][0].startswith("ERROR: The object spills over the slit edge in order(s) 11")


def test_per_order_plot_has_no_figure_text_when_nothing_was_logged(log: object, tmp_path: Path, monkeypatch) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: list(figure.texts))
    extractor = _plot_ready_extractor(extraction_note_logger(log), tmp_path)

    extractor.plot_extracted_spectrum_qc([_plot_order(10)])

    assert probes == [[]]


def test_catalogue_without_an_isolated_column_gives_no_calibration_lines(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    import soxspipe.commonutils as commonutils

    extractor = _extractor(log)
    extractor.arm = "NIR"
    extractor.dispersionMap = "synthetic-dispersion-map.fits"
    extractor.skylinesDF = pd.DataFrame({"WAVELENGTH": [500.0, 500.5], "FLUX": [10.0, 20.0]})
    monkeypatch.setattr(
        commonutils, "dispersion_map_to_pixel_arrays", lambda **kwargs: kwargs["orderPixelTable"].assign(fit_x=1.0)
    )

    # ACT
    localSkylines, calibrationSkylines = extractor._get_local_skylines_for_order(499.0, 501.0, 12, "fit_x")

    # ASSERT
    assert localSkylines.tolist() == [1.0, 1.0]
    assert len(calibrationSkylines) == 0


def test_debug_tuning_plots_every_iteration_of_the_diagnostic(log: object, tmp_path: Path) -> None:
    # ARRANGE
    from tests.unit._horne_vis_scene import CATALOGUE, build_extractor, build_orders, night_header

    extractor = build_extractor(log, tmp_path, night_header(), detectorParams={"dispersion-axis": "y"})
    extractor.debug = True
    plotCalls: list[tuple] = []
    extractor._plot_skyline_shift_diagnostic = lambda *args: plotCalls.append(args)
    scene = build_orders()
    scene = scene.loc[scene["order"] == 1]

    # ACT
    extractor.tune_wavelength_calibration_to_skylines(scene.copy(), "NIR")

    # ASSERT
    assert [call[-2] for call in plotCalls] == [0, 1, 2]
    assert {(call[-3], call[-1]) for call in plotCalls} == {("wavelength (nm)", "nm")}
    assert np.array_equal(plotCalls[0][6], CATALOGUE)


def _noisy_order_images(slitRows: int, columns: int, seed: int = 3, hasSpike: bool = False) -> dict[str, np.ndarray]:
    """Build a rectified order of constant flux plus gaussian noise, ready for `extract_single_order`.

    A spike multiplies one pixel by 50, which every slit row's profile fit treats as an outlier even at 5 sigma.
    """
    rng = np.random.default_rng(seed)
    flux = 1000.0 + rng.normal(0, 10, (slitRows, columns))
    if hasSpike:
        flux[slitRows // 2, columns // 2] *= 50
    return {
        "bpMask": np.zeros((slitRows, columns), dtype=bool),
        "fluxRaw": flux,
        "variance": np.ones((slitRows, columns)),
        "wavelength": np.tile(600.0 - 0.1 * np.arange(columns), (slitRows, 1)),
    }


def _extract_noisy_order(
    log: object, clippingSigma: float, clippingIterationLimit: int, hornePolyOrder: int, columns: int = 40
) -> None:
    """Extract a noisy 5-row order, discarding the spectrum, so a test can read what was logged."""
    extract_single_order(
        (pd.DataFrame({"order": [7] * columns}), _noisy_order_images(slitRows=5, columns=columns)),
        log,
        slitHalfLength=2,
        clippingSigma=clippingSigma,
        clippingIterationLimit=clippingIterationLimit,
        axisA="y",
        axisB="x",
        hornePolyOrder=hornePolyOrder,
    )


def _fit_noisy_profile(
    clippingSigma: float, clippingIterationLimit: int, hornePolyOrder: int, columns: int
) -> profile_clip_cap_rows:
    """Fit the profile of a noisy 5-row order and return the cap counts the fit reports."""
    slices = pd.DataFrame({"x": range(columns)})
    images = _noisy_order_images(slitRows=5, columns=columns)
    images["mask"] = images["bpMask"]
    _, _, capRows = fit_object_profile(
        slices,
        images,
        slitHalfLength=2,
        clippingSigma=clippingSigma,
        clippingIterationLimit=clippingIterationLimit,
        hornePolyOrder=hornePolyOrder,
        axisB="x",
        order=7,
        debug=False,
        plt=None,
    )
    return capRows


def test_object_profile_counts_rows_refitted_when_the_clipping_cap_is_reached() -> None:
    # ARRANGE / ACT: A ONE-SIGMA CLIP ALWAYS REJECTS POINTS, SO EVERY ROW STOPS AT THE ONE-PASS CAP WITH MANY SURVIVORS
    counts = _fit_noisy_profile(clippingSigma=1.0, clippingIterationLimit=1, hornePolyOrder=0, columns=40)

    # ASSERT
    assert counts == profile_clip_cap_rows(refitted=5, kept=0)


def test_object_profile_counts_rows_that_keep_their_last_fit_when_too_few_points_survive() -> None:
    # ARRANGE / ACT: TEN COLUMNS AND A DEGREE-7 FIT LEAVE TOO FEW POINTS FOR A REFIT AFTER A ONE-SIGMA CLIP
    counts = _fit_noisy_profile(clippingSigma=1.0, clippingIterationLimit=1, hornePolyOrder=7, columns=10)

    # ASSERT
    assert counts == profile_clip_cap_rows(refitted=0, kept=5)


def test_object_profile_counts_nothing_when_every_row_converges() -> None:
    # ARRANGE / ACT: A 7-SIGMA CLIP CANNOT REJECT ANY OF 40 POINTS (THE LARGEST POSSIBLE SAMPLE Z-SCORE IS ABOUT 6.2)
    counts = _fit_noisy_profile(clippingSigma=7.0, clippingIterationLimit=1, hornePolyOrder=0, columns=40)

    # ASSERT
    assert counts == profile_clip_cap_rows(refitted=0, kept=0)


def _fit_two_row_profile(
    fractions: np.ndarray, unmaskedColumns: int, hornePolyOrder: int, clippingSigma: float = 3.0
) -> tuple[dict[str, np.ndarray], profile_clip_cap_rows]:
    """Fit the profile of a two-row order whose first row holds `fractions` of each column's flux.

    The second row holds the rest. The first row is masked beyond its first `unmaskedColumns` columns.
    """
    columns = len(fractions)
    flux = np.vstack([fractions, 1.0 - fractions])
    mask = np.zeros((2, columns), dtype=bool)
    mask[0, unmaskedColumns:] = True
    images = {"fluxRaw": flux, "mask": mask}
    _, fitted, capRows = fit_object_profile(
        pd.DataFrame(index=range(columns)),
        images,
        slitHalfLength=1,
        clippingSigma=clippingSigma,
        clippingIterationLimit=5,
        hornePolyOrder=hornePolyOrder,
        axisB="x",
        order=7,
        debug=False,
        plt=None,
    )
    return fitted, capRows


@pytest.mark.parametrize(("survivingPoints", "zeroedRows"), [(0, 0), (1, 1), (7, 1)])
def test_object_profile_is_zero_for_a_row_with_no_more_points_than_the_polynomial_order(
    survivingPoints: int, zeroedRows: int
) -> None:
    # ARRANGE: A ROW WITH 1 OR 7 UNMASKED POINTS CANNOT CONSTRAIN A DEGREE-7 POLYNOMIAL.
    # A FULLY MASKED ROW IS ROUTINE, SO IT IS NOT COUNTED
    fractions = np.linspace(0.4, 0.6, 10)

    # ACT
    fitted, capRows = _fit_two_row_profile(fractions, unmaskedColumns=survivingPoints, hornePolyOrder=7)

    # ASSERT
    np.testing.assert_array_equal(fitted["objectProfile"][0], 0.0)
    assert capRows.zeroed == zeroedRows


def test_object_profile_keeps_the_last_valid_fit_when_clipping_leaves_too_few_points() -> None:
    # ARRANGE: PASS 1 FITS ALL 4 POINTS AND CLIPS 2 OF THEM, LEAVING FEWER THAN THE 3 A DEGREE-2 FIT NEEDS
    fractions = np.array([0.50, 0.56, 0.47, 0.55])
    columns = np.arange(len(fractions))
    lastValidFit = np.polyval(np.polyfit(columns, fractions, deg=2), columns)

    # ACT
    fitted, capRows = _fit_two_row_profile(fractions, unmaskedColumns=4, hornePolyOrder=2, clippingSigma=1.2)

    # ASSERT: THE SECOND ROW HOLDS THE REST OF EACH COLUMN, SO THE FIRST ROW'S NORMALISED PROFILE IS ITS OWN FIT
    np.testing.assert_allclose(fitted["objectProfile"][0], lastValidFit, atol=1e-9)
    assert capRows.zeroed == 0


def test_single_order_extraction_logs_the_rows_zeroed_for_too_few_points_at_debug_level(log: object) -> None:
    # ARRANGE: ONE SLIT ROW KEEPS A SINGLE UNMASKED PIXEL, TOO FEW FOR A DEGREE-7 FIT
    columns = 10
    images = _noisy_order_images(slitRows=5, columns=columns)
    images["bpMask"][2, 1:] = True

    # ACT
    extract_single_order(
        (pd.DataFrame({"order": [7] * columns}), images),
        log,
        slitHalfLength=2,
        clippingSigma=5.0,
        clippingIterationLimit=5,
        axisA="y",
        axisB="x",
        hornePolyOrder=7,
    )

    # ASSERT
    assert (
        "debug",
        "fit_object_profile: order 7: 1 slit rows had too few points for a degree-7 fit and got a zero profile",
    ) in log.messages


def test_single_order_extraction_logs_one_info_line_per_order_with_the_cap_counts(log: object) -> None:
    # ARRANGE / ACT
    _extract_noisy_order(log, clippingSigma=1.0, clippingIterationLimit=1, hornePolyOrder=0)

    # ASSERT
    assert log.messages == [
        (
            "info",
            "fit_object_profile: order 7: iteration limit of 1 reached with points still being clipped in 5 slit "
            "rows; 5 refitted to the surviving points, 0 kept their last fit because too few points survived",
        )
    ]


def test_single_order_extraction_reports_rows_that_kept_their_last_fit(log: object) -> None:
    # ARRANGE / ACT
    _extract_noisy_order(log, clippingSigma=1.0, clippingIterationLimit=1, hornePolyOrder=7, columns=10)

    # ASSERT
    assert len(log.messages) == 1
    assert "0 refitted to the surviving points, 5 kept their last fit" in log.messages[0][1]


def test_single_order_extraction_logs_nothing_when_every_row_converges(log: object) -> None:
    # ARRANGE / ACT
    _extract_noisy_order(log, clippingSigma=7.0, clippingIterationLimit=1, hornePolyOrder=0)

    # ASSERT
    assert log.messages == []


def _synthetic_orders_transformer(orders: dict[int, bool], columns: int) -> type:
    """A rectification collaborator class that hands out one synthetic order per key of orders (value: has a spike)."""

    class SyntheticOrdersTransformer(ClipRejectMappingStub):
        """Rectification collaborator that hands out synthetic orders."""

        def __init__(self, **kwargs: object) -> None:
            pass

        def cache_image(self, name: str, image: np.ndarray, **kwargs: object) -> None:
            pass

        def get_order_slices(self) -> list[pd.DataFrame]:
            return [pd.DataFrame({"order": [order] * columns}) for order in orders]

        def get_order_wavelength_ranges(self) -> list[tuple[float, float]]:
            return [(400.0, 700.0)] * len(orders)

        def get_order_rectified(self) -> list[dict[str, np.ndarray]]:
            return [_noisy_order_images(slitRows=5, columns=columns, hasSpike=hasSpike) for hasSpike in orders.values()]

    return SyntheticOrdersTransformer


def _run_serially(function: object, inputArray: list[object], **kwargs: object) -> list[object]:
    """Stand-in for fmultiprocess: call function on each item in-process, with the function's own keyword arguments."""
    fmultiprocessOnly = {"log", "poolSize", "timeout", "turnOffMP", "progressBar"}
    funcKwargs = {key: value for key, value in kwargs.items() if key not in fmultiprocessOnly}
    return [function(item, **funcKwargs) for item in inputArray]


def test_extract_logs_one_cap_line_for_each_order_that_has_capped_rows(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: THREE ORDERS RUN THROUGH THE REAL PER-ORDER EXTRACTION; ORDERS 7 AND 9 HOLD A SPIKE, ORDER 8 IS CLEAN
    import fundamentals

    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.clippingSigma = 5.0
    extractor.clippingIterationLimit = 1
    extractor.recipeSettings = {"horne-extraction-profile-poly-order": 0}
    orders = {7: True, 8: False, 9: True}
    columns = 40

    monkeypatch.setattr(transformerModule, "image_transformer", _synthetic_orders_transformer(orders, columns))
    monkeypatch.setattr(fundamentals, "fmultiprocess", _run_serially)
    extractor.merge_extracted_orders = lambda orders: (extraction.iloc[:0].copy(), {})

    # ACT
    extractor.extract()

    # ASSERT
    capLines = [message for level, message in log.messages if level == "info" and "iteration limit" in message]
    assert len(capLines) == 2
    assert "order 7:" in capLines[0]
    assert "order 9:" in capLines[1]


def test_extract_maps_the_clip_rejects_of_every_order_to_the_detector(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: ORDERS 7 AND 9 HOLD A SPIKE IN THE MIDDLE ROW AND COLUMN, WHICH THE RESIDUAL CLIP REJECTS (DY-2626)
    import fundamentals

    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.clippingSigma = 5.0
    extractor.clippingIterationLimit = 1
    extractor.recipeSettings = {"horne-extraction-profile-poly-order": 0}
    detectorMask = np.zeros((2, 3), dtype=bool)
    received: dict[int, np.ndarray] = {}
    synthetic = _synthetic_orders_transformer({7: True, 8: False, 9: True}, 40)

    class MappingTransformer(synthetic):
        def detector_mask_of_cells(
            self, cellMasks: dict[int, np.ndarray], minimumFraction: float = FLAGGED_PIXEL_AREA_FRACTION
        ) -> np.ndarray:
            received.update(cellMasks)
            return detectorMask

    monkeypatch.setattr(transformerModule, "image_transformer", MappingTransformer)
    monkeypatch.setattr(fundamentals, "fmultiprocess", _run_serially)
    extractor.merge_extracted_orders = lambda orders: (extraction.iloc[:0].copy(), {})

    # ACT
    extractor.extract()

    # ASSERT
    assert extractor.clipRejectMask is detectorMask
    assert sorted(received) == [7, 8, 9]
    assert all(cells.shape == (5, 40) and cells.dtype == bool for cells in received.values())
    assert received[7][2, 20]
    assert received[9][2, 20]


def test_extract_hands_the_minimum_profile_fraction_setting_to_every_order_extraction(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: TWO ORDERS RUN THROUGH THE REAL PER-ORDER EXTRACTION, WITH compute_extractions SPIED ON (DY-2195)
    import fundamentals

    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    horneModule = importlib.import_module("soxspipe.commonutils.horne_extraction")
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.clippingSigma = 5.0
    extractor.clippingIterationLimit = 1
    extractor.recipeSettings = {
        "horne-extraction-profile-poly-order": 0,
        "horne-extraction-minimum-profile-fraction": 0.25,
    }
    received = []
    originalCompute = horneModule.compute_extractions

    def spy(*args: object, **kwargs: object) -> pd.DataFrame:
        received.append(kwargs.get("minimumProfileFraction"))
        return originalCompute(*args, **kwargs)

    monkeypatch.setattr(transformerModule, "image_transformer", _synthetic_orders_transformer({7: False, 8: False}, 40))
    monkeypatch.setattr(fundamentals, "fmultiprocess", _run_serially)
    monkeypatch.setattr(horneModule, "compute_extractions", spy)
    extractor.merge_extracted_orders = lambda orders: (extraction.iloc[:0].copy(), {})

    # ACT
    extractor.extract()

    # ASSERT
    assert received == [0.25, 0.25]


def test_extract_hands_the_residual_clipping_sigma_setting_to_every_order_extraction(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: TWO ORDERS RUN THROUGH THE REAL PER-ORDER EXTRACTION, WITH compute_extractions SPIED ON (DY-2221)
    import fundamentals

    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    horneModule = importlib.import_module("soxspipe.commonutils.horne_extraction")
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.clippingSigma = 5.0
    extractor.clippingIterationLimit = 1
    extractor.recipeSettings = {
        "horne-extraction-profile-poly-order": 0,
        "horne-extraction-residual-clipping-sigma": 7.5,
    }
    received = []
    originalCompute = horneModule.compute_extractions

    def spy(*args: object, **kwargs: object) -> pd.DataFrame:
        received.append(kwargs.get("residualClippingSigma"))
        return originalCompute(*args, **kwargs)

    monkeypatch.setattr(transformerModule, "image_transformer", _synthetic_orders_transformer({7: False, 8: False}, 40))
    monkeypatch.setattr(fundamentals, "fmultiprocess", _run_serially)
    monkeypatch.setattr(horneModule, "compute_extractions", spy)
    extractor.merge_extracted_orders = lambda orders: (extraction.iloc[:0].copy(), {})

    # ACT
    extractor.extract()

    # ASSERT
    assert received == [7.5, 7.5]


@pytest.mark.parametrize("boxcarOnly", [False, True])
def test_an_order_with_every_pixel_masked_is_extracted_as_no_spectrum(log: object, boxcarOnly: bool) -> None:
    # ARRANGE: THE STARE TAIL FLAGS EVERY PIXEL OF AN ORDER THAT HAS NO SLIT RANGE COVERED BY EVERY FRAME (DY-2290)
    slices = pd.DataFrame({"order": [10] * 5})
    images = {
        "bpMask": np.ones((2, 5), dtype=bool),
        "fluxRaw": np.zeros((2, 5)),
        "variance": np.ones((2, 5)),
        "wavelength": np.array([[504.0, 503.0, 502.0, 501.0, 500.0], [504.0, 503.0, 502.0, 501.0, 500.0]]),
    }

    # ACT
    result = extract_single_order(
        (slices, images),
        log,
        slitHalfLength=1,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        boxcarOnly=boxcarOnly,
    ).extractions

    # ASSERT: AN EMPTY SPECTRUM WITH THE SCIENCE COLUMNS, WHICH THE CALLER CONCATENATES WITH THE OTHER ORDERS
    assert result is not None
    assert result.empty
    assert "extractedFluxOptimal" in result.columns


def _spectrum_rows(order: int, wavelengths: list[float], fluxes: list[float]) -> pd.DataFrame:
    """Return the extraction of one order as ``extract_single_order`` returns it, with the slit-edge flag."""
    return _merge_rows([(order, wavelengths, fluxes)], pixelScale=0.06).assign(slitEdgeTruncated=False)


def test_extract_merges_an_order_with_no_pixel_left_beside_its_neighbours_without_nan(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE: THE MIDDLE ORDER HAS EVERY PIXEL MASKED, SO ITS EXTRACTION IS EMPTY (DY-2290). THE EXTRACTOR RUNS ITS
    # REAL CONCATENATION, WAVELENGTH CORRECTION AND ORDER MERGE
    import fundamentals

    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    del extractor.merge_extracted_orders
    extractor.arm = "NIR"
    extractor.inst = "xsh"
    lowOrder = _spectrum_rows(10, [1000.00, 1000.06, 1000.12, 1000.18], [10.0, 12.0, 14.0, 16.0])
    emptyOrder = lowOrder.iloc[0:0].assign(order=11)
    highOrder = _spectrum_rows(12, [1000.24, 1000.30, 1000.36, 1000.42], [18.0, 20.0, 22.0, 24.0])
    transformerModule = importlib.import_module("soxspipe.commonutils.image_transformer")
    fakeTransformer = transformerModule.image_transformer

    class ThreeOrderTransformer(fakeTransformer):
        def get_order_slices(self) -> list[pd.DataFrame]:
            return [pd.DataFrame({"order": [order]}) for order in (10, 11, 12)]

        def get_order_wavelength_ranges(self) -> list[tuple[float, float]]:
            return [(999.0, 1001.0)] * 3

        def get_order_rectified(self) -> list[dict[str, np.ndarray]]:
            return [{}, {}, {}]

    monkeypatch.setattr(transformerModule, "image_transformer", ThreeOrderTransformer)
    monkeypatch.setattr(
        fundamentals,
        "fmultiprocess",
        lambda **kwargs: [OrderExtraction(rows, None) for rows in (lowOrder, emptyOrder, highOrder)],
    )
    withoutEmptyOrder = extractor.merge_extracted_orders(pd.concat([lowOrder, highOrder], ignore_index=True))[0]

    # ACT
    _, _, merged, _, _ = extractor.extract()

    # ASSERT: EVERY MERGED VALUE IS FINITE AND THE EMPTY ORDER CHANGED NOTHING IN THE ORDERS NEXT TO IT
    for column in ("WAVE", "FLUX_COUNTS", "VARIANCE", "SNR"):
        assert np.isfinite(merged[column].values.value).all()
    np.testing.assert_allclose(merged["WAVE"].values.value, withoutEmptyOrder["WAVE"].values.value)
    np.testing.assert_allclose(merged["FLUX_COUNTS"].values.value, withoutEmptyOrder["FLUX_COUNTS"].values.value)
    assert len(merged) > 0

    # THE FLUX CALIBRATION OF THE MERGED SPECTRUM IS FINITE TOO
    calibrated = calibrate_spectrum(
        tmp_path, log, monkeypatch, merged, responseWave=RESPONSE_WAVES, settings={"instrument": "xsh"}
    )
    assert np.isfinite(np.asarray(calibrated["FLUX_CALIBRATED"], dtype=float)).all()
