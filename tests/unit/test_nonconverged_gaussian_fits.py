"""A Gaussian fit that does not converge is rejected like one that fails the range check (DY-2410).

`fit_1d_gaussian_to_slices` (continuum slices) and `_calculate_resolution_on_slit` (arc-line widths) fit with
astropy's `LevMarLSQFitter`. The fitter reports a non-converged fit with `fit_info['ierr']` outside 1-4. The fitter
double below runs the real fit, so the fitted parameters pass the range checks, and then only overrides `ierr`.
"""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest
from astropy.modeling import fitting

from tests.unit.test_arc_line_resolution_fit import _gaussian_cut, _resolution_mapper
from tests.unit.test_continuum_detection import _detector

pytestmark = pytest.mark.unit
continuumModule = importlib.import_module("soxspipe.commonutils.detect_continuum")

CONVERGED_CODES = [1, 2, 3, 4]
NON_CONVERGED_CODES = [0, 5, 6, 7, 8]


def _install_fitter_reporting(monkeypatch: pytest.MonkeyPatch, ierr: int) -> list[float]:
    """Replace `LevMarLSQFitter` with a real fitter that reports ``ierr``; return the list of fitted means."""
    calls: list[float] = []
    realFitter = fitting.LevMarLSQFitter

    class ReportingFitter(realFitter):
        def __call__(self, *args, **kwargs):
            model = super().__call__(*args, **kwargs)
            self.fit_info["ierr"] = ierr
            calls.append(float(model.mean.value))
            return model

    monkeypatch.setattr(fitting, "LevMarLSQFitter", ReportingFitter)
    return calls


def _slice_detector(log: object, monkeypatch: pytest.MonkeyPatch, nSlices: int) -> tuple[object, pd.DataFrame]:
    """Return a detector whose every slice holds a clean Gaussian centred on sample 10, and its pixel table."""
    detector = _detector(log)
    detector.traceFrame = object()
    detector.sliceWidth = 3
    detector.detectorParams = {"dispersion-axis": "x"}
    detector.debug = False
    detector.peakSigmaLimit = 3.0
    detector.sliceAxis = "x"
    detector.sliceAntiAxis = "y"
    samplePositions = np.arange(21, dtype=float)
    gaussian = 20.0 * np.exp(-0.5 * ((samplePositions - 10.0) / 2.0) ** 2)
    monkeypatch.setattr(continuumModule, "cut_image_slice", lambda **kwargs: (gaussian.copy(), 5, 7.0))
    pixels = pd.DataFrame({"fit_x": np.full(nSlices, 15.0), "fit_y": np.full(nSlices, 7.0)})
    return detector, pixels


@pytest.mark.parametrize("ierr", CONVERGED_CODES)
def test_least_squares_fit_converged_accepts_the_converged_codes(ierr: int) -> None:
    # ARRANGE
    from soxspipe.commonutils.toolkit import least_squares_fit_converged

    fitter = fitting.LevMarLSQFitter()
    fitter.fit_info["ierr"] = ierr

    # ACT / ASSERT
    assert least_squares_fit_converged(fitter) is True


@pytest.mark.parametrize("ierr", NON_CONVERGED_CODES + [None])
def test_least_squares_fit_converged_rejects_other_codes(ierr: int | None) -> None:
    # ARRANGE
    from soxspipe.commonutils.toolkit import least_squares_fit_converged

    fitter = fitting.LevMarLSQFitter()
    fitter.fit_info["ierr"] = ierr

    # ACT / ASSERT
    assert least_squares_fit_converged(fitter) is False


def test_least_squares_fit_converged_rejects_a_fitter_without_fit_info() -> None:
    # ARRANGE
    from soxspipe.commonutils.toolkit import least_squares_fit_converged

    fitter = object()

    # ACT / ASSERT
    assert least_squares_fit_converged(fitter) is False


@pytest.mark.parametrize("ierr", [5, 8])
def test_a_non_converged_continuum_slice_fit_leaves_the_slice_unfitted(
    log: object, monkeypatch: pytest.MonkeyPatch, ierr: int
) -> None:
    # ARRANGE
    calls = _install_fitter_reporting(monkeypatch, ierr)
    detector, pixels = _slice_detector(log, monkeypatch, nSlices=2)

    # ACT
    result = detector.fit_1d_gaussian_to_slices(pixels, sliceLength=21)

    # ASSERT: THE FIT RAN AND ITS MEAN PASSES THE RANGE CHECK, YET NOTHING IS KEPT
    assert len(calls) == 2
    assert all(m == pytest.approx(10.0, abs=1e-3) for m in calls)
    for column in ("cont_x", "cont_y", "gauss_amplitude", "gauss_stddev", "gauss_mean"):
        assert result[column].isna().all(), column


@pytest.mark.parametrize("ierr", CONVERGED_CODES)
def test_a_converged_continuum_slice_fit_is_kept(log: object, monkeypatch: pytest.MonkeyPatch, ierr: int) -> None:
    # ARRANGE
    calls = _install_fitter_reporting(monkeypatch, ierr)
    detector, pixels = _slice_detector(log, monkeypatch, nSlices=1)

    # ACT
    result = detector.fit_1d_gaussian_to_slices(pixels, sliceLength=21)

    # ASSERT
    assert len(calls) == 1
    np.testing.assert_allclose(result.loc[0, "cont_x"], 15.0, rtol=0, atol=1e-6)
    np.testing.assert_allclose(result.loc[0, "cont_y"], 7.0, rtol=0, atol=1e-12)
    np.testing.assert_allclose(result.loc[0, "gauss_mean"], 10.0, rtol=0, atol=1e-6)
    np.testing.assert_allclose(result.loc[0, "gauss_stddev"], 2.0, rtol=0, atol=1e-6)
    np.testing.assert_allclose(result.loc[0, "gauss_amplitude"], 20.0, rtol=0, atol=1e-6)


def test_the_continuum_slice_fit_logs_the_non_converged_count_once(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    calls = _install_fitter_reporting(monkeypatch, 5)
    detector, pixels = _slice_detector(log, monkeypatch, nSlices=3)

    # ACT
    detector.fit_1d_gaussian_to_slices(pixels, sliceLength=21)

    # ASSERT
    assert len(calls) == 3
    notes = [m for level, m in log.messages if level == "debug" and "did not converge" in m]
    assert len(notes) == 1
    assert "3 of 3" in notes[0]


@pytest.mark.parametrize("ierr", [5, 8])
def test_a_non_converged_arc_line_fit_returns_no_resolution(
    log: object, monkeypatch: pytest.MonkeyPatch, ierr: int
) -> None:
    # ARRANGE
    calls = _install_fitter_reporting(monkeypatch, ierr)
    mapper, row = _resolution_mapper(log, _gaussian_cut(1.5))

    # ACT
    result = mapper._calculate_resolution_on_slit(row)

    # ASSERT: THE FIT RAN ON A LINE WHOSE WIDTH PASSES THE RANGE CHECK, YET NOTHING IS KEPT
    assert len(calls) == 1
    assert result.tolist() == [None, None]


@pytest.mark.parametrize("ierr", CONVERGED_CODES)
def test_a_converged_arc_line_fit_is_kept(log: object, monkeypatch: pytest.MonkeyPatch, ierr: int) -> None:
    # ARRANGE: THE RESULT OF THE UNPATCHED FITTER IS THE REFERENCE
    mapper, row = _resolution_mapper(log, _gaussian_cut(1.5))
    expected = mapper._calculate_resolution_on_slit(row).tolist()
    calls = _install_fitter_reporting(monkeypatch, ierr)

    # ACT
    result = mapper._calculate_resolution_on_slit(row)

    # ASSERT
    assert len(calls) == 1
    assert None not in expected
    assert result.tolist() == expected


def test_the_slit_resolution_measurement_logs_the_non_converged_count_once(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    calls = _install_fitter_reporting(monkeypatch, 5)
    mapper, row = _resolution_mapper(log, _gaussian_cut(1.5))
    table = pd.DataFrame([row, row])

    # ACT
    resolutions = mapper._measure_slit_resolutions(table)

    # ASSERT
    assert len(calls) == 2
    assert resolutions.isna().all().all()
    notes = [m for level, m in log.messages if level == "debug" and "did not converge" in m]
    assert len(notes) == 1
    assert "2 of 2" in notes[0]
