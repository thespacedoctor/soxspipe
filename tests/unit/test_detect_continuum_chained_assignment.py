"""Continuum-trace fitting never writes into a pandas slice of a caller's table (DY-1294).

The chained-assignment tests run under ``mode.chained_assignment = "raise"`` and keep the parent table alive, because
pandas only flags a write to a slice while the frame it was cut from still exists.
"""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData

from soxspipe.commonutils.detect_continuum import detect_continuum

pytestmark = pytest.mark.unit
continuumModule = importlib.import_module("soxspipe.commonutils.detect_continuum")

ROWS_PER_ORDER = 60
TRACE_STDDEV = 1.5
SOLUTION_CENTRE = 16.0


def _detector(log: object, *, orderDeg: int = 1, axisBDeg: int = 1) -> detect_continuum:
    detector = object.__new__(detect_continuum)
    detector.log = log
    detector.arm = "VIS"
    detector.axisA = "x"
    detector.axisB = "y"
    detector.orderDeg = orderDeg
    detector.axisBDeg = axisBDeg
    detector.recipeSettings = {
        "poly-fitting-residual-clipping-sigma": 3.0,
        "poly-clipping-iteration-limit": 4,
    }
    return detector


def _two_order_trace() -> pd.DataFrame:
    """Two orders with x = 1 + 2y + 0.5 order, one NaN row and one outlier."""
    orders = np.repeat([10.0, 11.0], 20)
    yValues = np.tile(np.arange(20, dtype=float), 2)
    table = pd.DataFrame(
        {
            "source": np.arange(40),
            "order": orders,
            "cont_y": yValues,
            "cont_x": 1.0 + 2.0 * yValues + 0.5 * orders,
        }
    )
    table.loc[5, "cont_x"] = 500.0
    table.loc[25, "cont_y"] = np.nan
    return table


def test_global_fit_of_a_filtered_trace_table_never_writes_into_the_caller_slice(log: object) -> None:
    # ARRANGE: THE CALLER PASSES A FILTERED VIEW AND KEEPS THE PARENT ALIVE, AS THE ORDER-EDGE CODE DOES
    detector = _detector(log)
    parent = _two_order_trace()
    parent["pre-clipped"] = False
    caller = parent.loc[parent["source"] != 39]

    # ACT
    with pd.option_context("mode.chained_assignment", "raise"):
        coefficients, fitted, clipped = detector.fit_global_polynomial(caller)

    # ASSERT: x = 1 + 0.5 ORDER + 2 y, SO TERMS (ORDER^0 y^0, ORDER^0 y^1, ORDER^1 y^0, ORDER^1 y^1)
    np.testing.assert_allclose(coefficients, [1.0, 2.0, 0.5, 0.0], rtol=0, atol=1e-8)
    assert set(clipped["source"]) == {5, 25}
    assert {5, 25, 39}.isdisjoint(set(fitted["source"]))
    np.testing.assert_allclose(fitted["cont_x_fit_res"], 0.0, rtol=0, atol=1e-8)


def test_global_fit_of_a_dropna_edge_table_never_writes_into_the_caller_slice(log: object) -> None:
    # ARRANGE: THE ORDER-EDGE DETECTOR PASSES table.dropna(...) WITH NO cont_x OR pre-clipped COLUMN
    detector = _detector(log)
    parent = _two_order_trace().rename(columns={"cont_x": "xcoord_upper", "cont_y": "ycoord"})
    parent.loc[5, "xcoord_upper"] = 1.0 + 2.0 * parent.loc[5, "ycoord"] + 0.5 * parent.loc[5, "order"]
    edges = parent.dropna(axis="index", how="any", subset=["ycoord"])

    # ACT
    with pd.option_context("mode.chained_assignment", "raise"):
        coefficients, fitted, clipped = detector.fit_global_polynomial(
            edges, axisACol="xcoord_upper", axisBCol="ycoord"
        )

    # ASSERT
    np.testing.assert_allclose(coefficients, [1.0, 2.0, 0.5, 0.0], rtol=0, atol=1e-8)
    assert len(fitted.index) == 39
    np.testing.assert_allclose(fitted["xcoord_upper_fit"], fitted["xcoord_upper"], rtol=0, atol=1e-8)


def _shift_for(yValues: np.ndarray) -> np.ndarray:
    """The object sits 1.9 to 2.1 pixels below the dispersion-solution centre, varying smoothly along the order."""
    return 1.9 + 0.2 * (yValues % ROWS_PER_ORDER) / (ROWS_PER_ORDER - 1)


def _stddev_for(yValues: np.ndarray) -> np.ndarray:
    """The trace width varies smoothly between 1.4 and 1.6 pixels, so sigma-clipping sees a real spread."""
    return TRACE_STDDEV - 0.1 + 0.2 * ((7 * yValues) % ROWS_PER_ORDER) / (ROWS_PER_ORDER - 1)


def _gaussian_slice(**kwargs: object) -> tuple[np.ndarray, int, float]:
    """A cross-dispersion slice holding a Gaussian at the true trace position for this sample."""
    x = float(kwargs["x"])
    y = float(kwargs["y"])
    length = int(kwargs["length"])
    lengthOffset = int(x - length / 2)
    trueCentre = SOLUTION_CENTRE - _shift_for(np.array([y]))[0]
    stddev = _stddev_for(np.array([y]))[0]
    pixels = np.arange(length, dtype=float)
    data = 100.0 * np.exp(-0.5 * ((pixels - (trueCentre - lengthOffset)) / stddev) ** 2)
    return data, lengthOffset, y


def _trace_sampler(log: object, monkeypatch: pytest.MonkeyPatch, *, inst: str, orders: list[float]) -> detect_continuum:
    detector = _detector(log)
    detector.inst = inst
    detector.recipeName = "soxs-stare"
    detector.traceFrame = CCDData(np.ones((32, 32)), unit=u.electron)
    detector.kw = lambda key: {"DPR_TYPE": "DPR TYPE", "WIN_BINX": "BINX", "WIN_BINY": "BINY"}[key]
    detector.recipeSettings.update({"slice-length": 12, "peak-sigma-limit": 3.0, "slice-width": 5})
    detector.debug = False
    detector.qc = pd.DataFrame()
    detector.dateObs = "2024-01-02T03:04:05"
    detector.sliceWidth = 5
    detector.detectorParams = {"dispersion-axis": "y"}
    detector.sliceAxis = "x"
    detector.sliceAntiAxis = "y"
    rowCount = ROWS_PER_ORDER * len(orders)
    samples = pd.DataFrame(
        {
            "order": np.repeat(orders, ROWS_PER_ORDER),
            "wavelength": np.linspace(500.0, 700.0, rowCount),
            "fit_x": np.full(rowCount, SOLUTION_CENTRE),
            "fit_y": np.arange(rowCount, dtype=float),
        }
    )
    monkeypatch.setattr(detector, "create_pixel_arrays", lambda: (samples.copy(), 1, 1))
    monkeypatch.setattr("soxspipe.commonutils.toolkit.quicklook_image", lambda **_: None)
    monkeypatch.setattr(continuumModule, "cut_image_slice", _gaussian_slice)
    return detector


def test_soxs_vis_trace_sampling_never_writes_into_the_strided_probe_slices(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: THE VIS SAMPLER PROBES EVERY 10TH ROW OF EACH ORDER PAIR BEFORE THE FULL FIT
    detector = _trace_sampler(log, monkeypatch, inst="soxs", orders=[1.0, 2.0, 3.0, 4.0])

    # ACT
    with pd.option_context("mode.chained_assignment", "raise"):
        result, detectionPercentage = detector.sample_trace()

    # ASSERT: EVERY SAMPLE IS FOUND AT ITS TRUE POSITION
    assert detectionPercentage == pytest.approx(100.0)
    assert result.groupby("order").size().to_dict() == {1.0: 60, 2.0: 60, 3.0: 60, 4.0: 60}
    expected = SOLUTION_CENTRE - _shift_for(result["fit_y"].to_numpy())
    np.testing.assert_allclose(result["cont_x"], expected, rtol=0, atol=1e-3)
    np.testing.assert_allclose(result["gauss_stddev"], _stddev_for(result["fit_y"].to_numpy()), rtol=0, atol=1e-3)
    assert result["pre-clipped"].eq(False).all()


def test_trace_sampling_never_writes_into_the_strided_probe_slices_outside_soxs_vis(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])

    # ACT
    with pd.option_context("mode.chained_assignment", "raise"):
        result, detectionPercentage = detector.sample_trace()

    # ASSERT
    assert detectionPercentage == pytest.approx(100.0)
    expected = SOLUTION_CENTRE - _shift_for(result["fit_y"].to_numpy())
    np.testing.assert_allclose(result["cont_x"], expected, rtol=0, atol=1e-3)
    assert result["pre-clipped"].eq(False).all()


def test_trace_sampling_outside_soxs_vis_recovers_after_a_widened_slice_probe(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: THE FIRST PROBE FINDS NOTHING, SO THE SAMPLER RETRIES WITH A WIDER SLICE THAT FINDS THE TRACE
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])
    calls = []

    def fit_slices(orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        calls.append(len(orderPixelTable.index))
        yValues = orderPixelTable["fit_y"].to_numpy()
        found = len(calls) > 1
        return orderPixelTable.assign(
            cont_x=SOLUTION_CENTRE - _shift_for(yValues) if found else np.nan,
            cont_y=yValues if found else np.nan,
            gauss_stddev=_stddev_for(yValues) if found else np.nan,
        )

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    result, detectionPercentage = detector.sample_trace()

    # ASSERT: TWO STRIDED PROBES, THEN ONE FULL FIT OF THE WHOLE TABLE
    assert calls == [12, 12, 120]
    assert detectionPercentage == pytest.approx(100.0)
    assert len(result.index) == 120


def _found(orderPixelTable: pd.DataFrame, stddev: np.ndarray | None = None) -> pd.DataFrame:
    """The slice-fit result for a trace that is found at every sample."""
    yValues = orderPixelTable["fit_y"].to_numpy()
    return orderPixelTable.assign(
        cont_x=SOLUTION_CENTRE - _shift_for(yValues),
        cont_y=yValues,
        gauss_stddev=_stddev_for(yValues) if stddev is None else stddev,
    )


def _not_found(orderPixelTable: pd.DataFrame) -> pd.DataFrame:
    """The slice-fit result for a trace that is found nowhere."""
    return orderPixelTable.assign(cont_x=np.nan, cont_y=np.nan, gauss_stddev=np.nan)


def test_trace_sampling_outside_soxs_vis_makes_one_strided_probe_then_one_full_fit_when_the_first_probe_succeeds(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])
    calls = []

    def fit_slices(orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        calls.append(len(orderPixelTable.index))
        return _found(orderPixelTable)

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    detector.sample_trace()

    # ASSERT
    assert calls == [12, 120]


@pytest.mark.parametrize("inst", ["xsh", "soxs"])
def test_trace_sampling_outside_soxs_vis_retries_every_row_when_both_strided_probes_find_no_shift(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    inst: str,
) -> None:
    # ARRANGE: THE TRACE IS ONLY FOUND WHEN EVERY ROW IS SAMPLED, SO BOTH EVERY-10TH-ROW PROBES COME BACK NAN
    detector = _trace_sampler(log, monkeypatch, inst=inst, orders=[10.0, 11.0])
    detector.arm = "NIR"
    calls = []

    def fit_slices(orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        calls.append(len(orderPixelTable.index))
        return _found(orderPixelTable) if len(orderPixelTable.index) == 120 else _not_found(orderPixelTable)

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    result, detectionPercentage = detector.sample_trace()

    # ASSERT: TWO STRIDED PROBES, THEN THE EVERY-ROW PROBE, THEN THE FULL FIT
    assert calls == [12, 12, 120, 120]
    assert detectionPercentage == pytest.approx(100.0)
    assert len(result.index) == 120


def test_trace_sampling_outside_soxs_vis_raises_only_after_trying_every_row(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: NO SAMPLING DENSITY FINDS THE TRACE
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])
    calls = []

    def fit_slices(orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        calls.append(len(orderPixelTable.index))
        return _not_found(orderPixelTable)

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    with pytest.raises(ValueError, match="NO OBJECT TRACE"):
        detector.sample_trace()

    # ASSERT: THE EVERY-ROW PROBE WAS ISSUED BEFORE GIVING UP
    assert 120 in calls
    assert calls[-1] == 120


def test_object_trace_sampling_failure_names_the_object_frame_and_orders_not_the_flat(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: ORDER 10 HOLDS A TRACE, ORDER 11 HOLDS NONE AT ANY SAMPLING DENSITY (DY-2699)
    detector = _trace_sampler(log, monkeypatch, inst="soxs", orders=[10.0, 11.0])
    detector.arm = "NIR"
    detector.recipeName = "soxs-nod"

    def fit_slices(orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        found = _found(orderPixelTable)
        isOrder11 = (found["order"] == 11.0).to_numpy()
        return found.assign(
            cont_x=found["cont_x"].where(~isOrder11),
            cont_y=found["cont_y"].where(~isOrder11),
            gauss_stddev=found["gauss_stddev"].where(~isOrder11),
        )

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    with pytest.raises(ValueError) as raised:
        detector.sample_trace()

    # ASSERT
    message = str(raised.value)
    assert "FLAT" not in message
    assert "OBJECT TRACE" in message
    assert "NIR FRAME OBSERVED 2024-01-02T03:04:05" in message
    assert "ORDER(S) 11 " in message


def test_order_centre_trace_sampling_failure_still_blames_the_flat_lamp_frames(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: AN ORDER-CENTRE LAMP FRAME WITH NO TRACE ANYWHERE
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])
    detector.recipeName = "soxs-order-centres"
    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", lambda orderPixelTable, **_: _not_found(orderPixelTable))

    # ACT
    with pytest.raises(ValueError) as raised:
        detector.sample_trace()

    # ASSERT
    assert "FLUX IN THE INPUT FLAT FRAMES IS TOO LOW" in str(raised.value)


def test_trace_sampling_outside_soxs_vis_fits_the_full_table_with_the_retry_trace_width(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: THE FIRST PROBE FINDS ONLY 4 POINTS PER ORDER (WIDTH ~3), SO ITS SHIFT IS NAN; THE RETRY FINDS WIDTH ~1.5
    detector = _trace_sampler(log, monkeypatch, inst="xsh", orders=[10.0, 11.0])
    calls = []
    widths = []

    def fit_slices(orderPixelTable: pd.DataFrame, medianStddev: object = False, **_: object) -> pd.DataFrame:
        calls.append(len(orderPixelTable.index))
        widths.append(medianStddev)
        if len(calls) > 1:
            return _found(orderPixelTable)
        rank = orderPixelTable.groupby("order").cumcount().to_numpy()
        found = _found(orderPixelTable, stddev=np.where(rank < 4, 3.0 + 0.1 * rank, 0.1))
        return found.assign(cont_x=found["cont_x"].where(rank < 4), cont_y=found["cont_y"].where(rank < 4))

    monkeypatch.setattr(detector, "fit_1d_gaussian_to_slices", fit_slices)

    # ACT
    detector.sample_trace()

    # ASSERT: THE FULL-TABLE FIT GETS THE RETRY'S WIDTH (~1.5), NOT THE FIRST PROBE'S (~3.2)
    assert calls == [12, 12, 120]
    assert widths[0] is False
    assert widths[2] == pytest.approx(TRACE_STDDEV, abs=0.2)
