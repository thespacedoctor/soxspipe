"""The arm-end guard of the response clip, and the telluric wing reference window beside another region (DY-2609)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.response_fit import fit_log_spline, fit_response_curve, grow_telluric_wings

pytestmark = pytest.mark.unit

KNOT_SPACING = 30.0
CLIP_SIGMA_LOW = 4.0
CLIP_SIGMA_HIGH = 2.5
MAX_ITERATIONS = 10
BIN_ERROR = 0.006
# SCATTER OF THE CONTINUUM BINS ABOUT THE TRUE CURVE, A LITTLE ABOVE THEIR ERROR AS IN THE REAL NIR BINS
CONTINUUM_SCATTER = 0.009
# THE NIR BLUE END OF DY-2604 AFTER THE 810-835 NM TELLURIC MASK: TWO BINS 0.4 AND 0.2 IN LOG ABOVE THE CONTINUUM,
# NOISIER THAN THE REST OF THE ARM (GD71: 0.39 AND 0.16 ABOVE, ERRORS 0.027 AND 0.011)
ARM_END_RISE = (0.40, 0.20)
ARM_END_ERROR = (0.03, 0.012)
TELLURIC_GAP_NM = (810.0, 835.0)


class _RecordingLog:
    def __init__(self) -> None:
        self.infos: list[str] = []

    def info(self, message: str) -> None:
        self.infos.append(message)

    def debug(self, message: str) -> None:
        pass

    def warning(self, message: str) -> None:
        pass


def _bins_with_raised_blue_end() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return 5 nm bins of a gentle log response, with a telluric gap, whose first two bins sit well above it."""
    binWave = np.arange(802.5, 1100.0, 5.0)
    binWave = binWave[(binWave < TELLURIC_GAP_NM[0]) | (binWave > TELLURIC_GAP_NM[1])]
    noise = CONTINUUM_SCATTER * np.random.default_rng(1).standard_normal(binWave.size)
    binLog = 3.0 + 0.0005 * (binWave - 800.0) + noise
    binLog[: len(ARM_END_RISE)] += ARM_END_RISE
    binErr = np.full(binWave.size, BIN_ERROR)
    binErr[: len(ARM_END_ERROR)] = ARM_END_ERROR
    return binWave, binLog, binErr


def _fit(
    binWave: np.ndarray, binLog: np.ndarray, binErr: np.ndarray, minRunBins: int, log: object = None
) -> tuple[object, np.ndarray]:
    return fit_log_spline(
        binWave,
        binLog,
        binErr,
        KNOT_SPACING,
        CLIP_SIGMA_LOW,
        CLIP_SIGMA_HIGH,
        MAX_ITERATIONS,
        log=log,
        penalty=1.0,
        armEndMinRunBins=minRunBins,
    )


def test_without_the_guard_the_high_clip_rejects_the_raised_run_at_the_arm_end() -> None:
    # ARRANGE
    binWave, binLog, binErr = _bins_with_raised_blue_end()

    # ACT
    _, kept = _fit(binWave, binLog, binErr, minRunBins=0)

    # ASSERT
    assert not kept[: len(ARM_END_RISE)].any()


def test_the_guard_keeps_a_raised_run_at_the_blue_arm_end_and_logs_it() -> None:
    # ARRANGE
    binWave, binLog, binErr = _bins_with_raised_blue_end()
    log = _RecordingLog()

    # ACT
    spline, kept = _fit(binWave, binLog, binErr, minRunBins=2, log=log)
    unguardedSpline, _ = _fit(binWave, binLog, binErr, minRunBins=0)

    # ASSERT: THE RUN STAYS IN THE FIT, SO THE CURVE RISES TOWARDS IT INSTEAD OF CONTINUING THE CONTINUUM
    assert kept[: len(ARM_END_RISE)].all()
    assert spline(binWave[0]) > unguardedSpline(binWave[0]) + 0.05
    assert len(log.infos) == 1
    assert "802.5, 807.5 nm" in log.infos[0]
    assert "2 bins" in log.infos[0]


def test_the_guard_keeps_a_raised_run_at_the_red_arm_end() -> None:
    # ARRANGE: THE SAME BINS, MIRRORED SO THE RAISED RUN IS AT THE RED END
    binWave, binLog, binErr = _bins_with_raised_blue_end()
    mirroredWave = 2000.0 - binWave[::-1]

    # ACT
    _, kept = _fit(mirroredWave, binLog[::-1].copy(), binErr[::-1].copy(), minRunBins=2)

    # ASSERT
    assert kept[-len(ARM_END_RISE) :].all()


def test_a_single_raised_bin_at_the_arm_end_is_still_clipped() -> None:
    # ARRANGE
    binWave, binLog, binErr = _bins_with_raised_blue_end()
    binLog[1 : len(ARM_END_RISE)] -= ARM_END_RISE[1:]
    log = _RecordingLog()

    # ACT
    _, kept = _fit(binWave, binLog, binErr, minRunBins=2, log=log)

    # ASSERT
    assert not kept[0]
    assert kept[1]
    assert log.infos == []


def test_a_raised_run_inside_the_arm_is_still_clipped_as_absorption() -> None:
    # ARRANGE: THE SAME RISE, MOVED FROM THE ARM END TO 897.5-902.5 NM
    binWave, binLog, binErr = _bins_with_raised_blue_end()
    binLog[: len(ARM_END_RISE)] -= ARM_END_RISE
    inside = np.flatnonzero((binWave >= 897.0) & (binWave <= 903.0))
    binLog[inside] += ARM_END_RISE

    # ACT
    _, kept = _fit(binWave, binLog, binErr, minRunBins=2)

    # ASSERT
    assert not kept[inside].any()


def test_fit_response_curve_reads_the_guard_from_the_settings() -> None:
    # ARRANGE: RAW SAMPLES EVERY 0.5 NM THAT BIN INTO THE RAISED-BLUE-END BINS
    binWave, binLog, _ = _bins_with_raised_blue_end()
    wave = np.arange(800.25, 1102.5, 0.5)
    logResponse = np.interp(wave, binWave, binLog)
    ratio = np.exp(logResponse) * (1.0 + 0.002 * np.random.default_rng(3).standard_normal(wave.size))
    settings = {
        "telluric_regions": [list(TELLURIC_GAP_NM)],
        "stellar_lines": [],
        "line_half_width_nm": 2.5,
        "bin_width_nm": 5.0,
        "min_bin_samples": 5,
        "knot_spacing_nm": KNOT_SPACING,
        "clip_sigma_low": CLIP_SIGMA_LOW,
        "clip_sigma_high": CLIP_SIGMA_HIGH,
        "max_iteration": MAX_ITERATIONS,
        "smoothing_penalty": 1.0,
    }

    # ACT
    unguarded = fit_response_curve(wave, ratio, {**settings, "arm_end_min_run_bins": 0})
    guarded = fit_response_curve(wave, ratio, {**settings, "arm_end_min_run_bins": 2})

    # ASSERT
    assert unguarded.fitRange[0] > TELLURIC_GAP_NM[1]
    assert guarded.fitRange[0] < 805.0


def test_a_bin_in_the_wing_reach_of_another_region_does_not_define_the_continuum() -> None:
    # ARRANGE: THE RED-SIDE REFERENCE WINDOW OF 810-835 NM (865-895 NM) IS RAISED BY THE BLUE WING OF 890-980 NM
    binWave = np.concatenate([np.arange(837.5, 890.0, 5.0), np.arange(982.5, 1100.0, 5.0)])
    binLog = np.full(binWave.size, 3.0)
    nextWing = (binWave > 860.0) & (binWave < 890.0)
    binLog[nextWing] += 0.004 * (binWave[nextWing] - 860.0)
    binErr = np.full(binWave.size, 0.003)
    regions = [[810.0, 835.0], [890.0, 980.0]]

    # ACT
    wingMask = grow_telluric_wings(binWave, binLog, binErr, regions, 30.0, 30.0, 0.05)

    # ASSERT: THE FLAT BINS NEXT TO 835 NM ARE NOT TAKEN FOR A RAISED WING
    assert not wingMask[binWave < 860.0].any()
