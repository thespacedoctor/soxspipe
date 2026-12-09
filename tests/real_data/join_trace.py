"""The slit position of the object on each side of every order join of a rectified 2D stare spectrum (DY-2654).

DY-2647 shifts each SOXS stare order of `<stem>_2D.fits` by its slit-illumination offset, so the object should sit
at the same slit position on both sides of an order join. For each pair of neighbouring orders, one window sits just
blue and one just red of the middle of their overlap. The slit profile of a window is the median over its columns of
the good cells, and its peak is the brightest row refined by a parabola. The offset of a join is the red peak minus
the blue peak.

A join is checked only when both of its windows lie outside the major telluric bands and the peak of each clears a
contrast floor. Every join is still measured, so the gate reports all of them. The method is that of the workspace
script `output/dy-2647/join_peaks.py`.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

import numpy as np
from astropy.io import fits

# WINDOW WIDTH, AND GAP FROM THE MIDDLE OF THE OVERLAP, AS FRACTIONS OF THE WAVELENGTH
WINDOW_FRACTION = 0.01
GAP_FRACTION = 0.002
# THE MAJOR NIR TELLURIC BANDS (NM). A WINDOW THAT REACHES INTO ONE IS SKIPPED: THE OBJECT IS ABSORBED THERE, SO
# THE PEAK CAN LAND ON SLIT-END STRUCTURE (THE GATE'S NIR JOIN 15-14 AT 1342 NM READ -5.75 ARCSEC AT CONTRAST 170)
TELLURIC_BANDS_NM = ((1340.0, 1450.0), (1800.0, 1950.0))
# THE SMALLER WINDOW CONTRAST (PROFILE PEAK OVER MEDIAN ABSOLUTE PROFILE) A JOIN NEEDS TO BE CHECKED. ON THE GATE
# PRODUCTS EVERY JOIN OUTSIDE THE TELLURIC BANDS READS 100 OR MORE, AND THE NOISE JOIN 11-10 AT 1853 NM READS 1.5.
# FAINT FRAMES SHOW FALSE SLIT-END PEAKS UP TO CONTRAST 17 (DY-2647 A/B), SO THE FLOOR SITS ABOVE THOSE
CONTRAST_FLOOR = 20.0
# A PROFILE NEEDS THIS MANY FINITE ROWS TO GIVE A PEAK
MIN_FINITE_ROWS = 5

CHECKED = "checked"
TELLURIC = "telluric"
LOW_CONTRAST = "low contrast"


@dataclass(frozen=True)
class JoinTrace:
    """The slit peaks of the object on each side of one order join."""

    blueOrder: int
    redOrder: int
    # THE MIDDLE OF THE OVERLAP OF THE TWO ORDERS (NM)
    middle: float
    bluePeak: float
    redPeak: float
    contrast: float
    isTelluric: bool

    @property
    def label(self) -> str:
        """`<blue order>-<red order>@<overlap middle in nm>`, as the gate reports it."""
        return f"{self.blueOrder}-{self.redOrder}@{self.middle:.1f}"

    @property
    def offset(self) -> float:
        """The red peak minus the blue peak (arcsec)."""
        return self.redPeak - self.bluePeak

    @property
    def status(self) -> str:
        """`CHECKED`, `TELLURIC` or `LOW_CONTRAST`: only a `CHECKED` join is held to the gate's limit."""
        if self.isTelluric:
            return TELLURIC
        # WRITTEN AS `not >=` SO A NAN CONTRAST (A WINDOW WITH NO PEAK) IS LOW CONTRAST
        if not self.contrast >= CONTRAST_FLOOR:
            return LOW_CONTRAST
        return CHECKED


def world_axis(header: fits.Header, axis: int) -> np.ndarray:
    """Return the world coordinate of every pixel along one axis, for a linear or a `-LOG` axis."""
    crval, cdelt, crpix = header[f"CRVAL{axis}"], header[f"CDELT{axis}"], header[f"CRPIX{axis}"]
    pixels = np.arange(header[f"NAXIS{axis}"]) + 1
    if str(header.get(f"CTYPE{axis}", "")).endswith("-LOG"):
        return crval * np.exp(cdelt / crval * (pixels - crpix))
    return crval + cdelt * (pixels - crpix)


def order_ranges(orders: np.ndarray, wave: np.ndarray) -> list[tuple[float, float, int]]:
    """Return `(min wavelength, max wavelength, order)` of each order, sorted by wavelength."""
    ranges = []
    for order in np.unique(orders):
        orderWave = wave[(orders == order) & np.isfinite(wave)]
        if len(orderWave):
            ranges.append((float(orderWave.min()), float(orderWave.max()), int(order)))
    return sorted(ranges)


def _slit_peak(profile: np.ndarray, slit: np.ndarray) -> float:
    if np.isfinite(profile).sum() < MIN_FINITE_ROWS:
        return math.nan
    row = int(np.nanargmax(profile))
    if 0 < row < len(profile) - 1 and np.all(np.isfinite(profile[row - 1 : row + 2])):
        below, top, above = profile[row - 1 : row + 2]
        curvature = below - 2 * top + above
        fraction = 0.5 * (below - above) / curvature if curvature != 0 else 0.0
        return float(slit[row] + fraction * (slit[1] - slit[0]))
    return float(slit[row])


def _contrast(profile: np.ndarray) -> float:
    if np.isfinite(profile).sum() < MIN_FINITE_ROWS:
        return math.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.nanmax(profile) / np.nanmedian(np.abs(profile)))


def _window_profile(flux: np.ndarray, wave: np.ndarray, low: float, high: float) -> np.ndarray:
    columns = (wave >= low) & (wave <= high)
    if not columns.any() or not np.isfinite(flux[:, columns]).any():
        return np.full(flux.shape[0], np.nan)
    with warnings.catch_warnings():
        # A ROW WITH NO GOOD CELL IN THE WINDOW IS NAN, AS IT SHOULD BE
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(flux[:, columns], axis=1)


def _in_telluric_band(low: float, high: float) -> bool:
    return any(low < bandHigh and high > bandLow for bandLow, bandHigh in TELLURIC_BANDS_NM)


def measure_join_traces(
    flux: np.ndarray,
    quality: np.ndarray,
    header: fits.Header,
    ranges: Sequence[tuple[float, float, int]],
) -> list[JoinTrace]:
    """Return one `JoinTrace` for each pair of neighbouring orders in `ranges`, which is sorted by wavelength.

    `flux` and `quality` are the `FLUX` and `QUAL` images of a rectified 2D spectrum (slit rows by wavelength
    columns) and `header` is the `FLUX` header that holds their world axes. Only cells with a quality of 0 count.
    """
    goodFlux = np.where(quality == 0, np.asarray(flux, dtype=float), np.nan)
    wave = world_axis(header, 1)
    slit = world_axis(header, 2)
    joins = []
    for (_, blueMax, blueOrder), (redMin, _, redOrder) in pairwise(ranges):
        middle = 0.5 * (redMin + blueMax)
        width, gap = WINDOW_FRACTION * middle, GAP_FRACTION * middle
        windows = ((middle - gap - width, middle - gap), (middle + gap, middle + gap + width))
        profiles = [_window_profile(goodFlux, wave, low, high) for low, high in windows]
        bluePeak, redPeak = (_slit_peak(profile, slit) for profile in profiles)
        # NAN WHEN EITHER WINDOW HAS NO PEAK, SO SUCH A JOIN IS NEVER CHECKED
        contrasts = [_contrast(profile) for profile in profiles]
        joins.append(
            JoinTrace(
                blueOrder=blueOrder,
                redOrder=redOrder,
                middle=middle,
                bluePeak=bluePeak,
                redPeak=redPeak,
                contrast=math.nan if any(math.isnan(c) for c in contrasts) else min(contrasts),
                isTelluric=any(_in_telluric_band(low, high) for low, high in windows),
            )
        )
    return joins


def join_problems(joins: Sequence[JoinTrace], expectedChecked: int, offsetLimit: float, isAsserted: bool) -> list[str]:
    """Return one message per way the joins of one arm fail the gate; an empty list passes.

    The number of `CHECKED` joins must equal `expectedChecked`, since a join that drops below the contrast floor
    means the 2D lost the object there, and every `CHECKED` join must have `|offset| <= offsetLimit` (arcsec). An
    arm that is not asserted (`isAsserted` false) is report-only and never fails.
    """
    if not isAsserted:
        return []
    checked = [join for join in joins if join.status == CHECKED]
    problems = []
    if len(checked) != expectedChecked:
        statuses = ", ".join(f"{join.label} {join.status}" for join in joins)
        problems.append(f"{len(checked)} joins checked, expected {expectedChecked}: {statuses}")
    # WRITTEN AS `not <=` SO A NAN OFFSET FAILS RATHER THAN PASSES
    problems.extend(
        f"the object moves along the slit by more than {offsetLimit} arcsec at {join.label}: {join.offset:+.3f} arcsec"
        for join in checked
        if not abs(join.offset) <= offsetLimit
    )
    return problems


def read_join_traces(twoDPath: Path, extractedOrdersPath: Path) -> list[JoinTrace]:
    """Measure every order join of a `<stem>_2D.fits`, with the order ranges from its `_EXTRACTED_ORDERS.fits`."""
    with fits.open(extractedOrdersPath) as extractedHdus:
        table = extractedHdus[1].data
        ranges = order_ranges(np.asarray(table["order"]), np.asarray(table["wavelengthMean"], dtype=float))
    with fits.open(twoDPath) as twoDHdus:
        flux = np.asarray(twoDHdus["FLUX"].data, dtype=float)
        quality = np.asarray(twoDHdus["QUAL"].data)
        header = twoDHdus["FLUX"].header.copy()
    return measure_join_traces(flux, quality, header, ranges)
