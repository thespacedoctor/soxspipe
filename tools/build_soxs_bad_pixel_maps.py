#!/usr/bin/env python
"""*build the SOXS bad-pixel maps that soxspipe ships, from the raw calibration frames of the archive*

This is a developer tool for DY-1337. It is not part of a reduction and not in the soxspipe command line. It writes
`BP_MAP_RP_NIR.fits`, `BP_MAP_RP_VIS_1x1.fits`, `BP_MAP_RP_VIS_2x1.fits` and `BP_MAP_RP_VIS_2x2.fits`.

**Usage**

Run it with the `soxspipe` environment interpreter from the root of the repository. `--archive` is a prepared soxspipe
workspace that holds the SOXS commissioning raw frames and their `soxspipe.db`. The tool only reads it. A full build
reads about 3000 raw frames, takes about 10 min and needs about 5 GB of memory.

```bash
PYTHONPATH=. ~/anaconda/envs/soxspipe/bin/python tools/build_soxs_bad_pixel_maps.py \\
    --archive /Volumes/SOXS/raw_archive/soxs_commissioning_data
```

Give `--out-dir` to write the maps to another folder, and `--date` to set the build date of the headers.

**Inputs**

Every stack is the median of the trimmed raw frames of one night. No soxspipe recipe runs, so the clipping of the
master calibrations does not change the stacks. The nights are fixed in this file, two for each period between
detector warm-ups. A NIR dark of 60 s or longer taken with the slit wheel simulated (`ESO INS NISE SWSIM = T`) is left
out, because it can carry a band of light along order 10 (DY-2714). The header of the NIR map gives how many were
checked and how many were left out. A stack with a pixel that is not finite stops the build.

**NIR map**

- Hot candidates are the pixels more than 0.1 e-/s above the median of the 17 x 600 s darks of 2026-05-14.
- The stability gate is the fraction of those candidates that are also more than 0.1 e-/s above the median on both
  nights of a period, in more than half of the periods. At 0.9 or more the candidates are the hot pixels.
- Below 0.9 the hot pixels are those with a dark rate of at least 0.5 e-/s on both nights, in more than half of
  the periods.
- A low-response pixel reads below 0.7 of its neighborhood in the lamp flats, by more than 5 sigma, on both nights of a
  period, in more than half of the periods that measured it (two at least).

**VIS maps**

- A hot pixel has a dark rate above 100 e-/hr in the 600 s darks of 2025-05-13, the only VIS darks in the archive.
- A low-response pixel reads below 0.8, with the same rules as NIR.
- The 2x1 and 2x2 maps are binned from the 1x1 map. A binned pixel is bad when any 1x1 pixel under it is bad.

**Output**

The primary image is 1 at a bad pixel and 0 elsewhere, on the trimmed science pixels. The `REASON` image holds the
reason bits, 1 for hot and 4 for low response. The primary header holds the thresholds, the gate result, the counts and
the input nights.
"""

from __future__ import annotations

import argparse
import sqlite3
from collections.abc import Mapping, Sequence
from contextlib import closing
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[1]
RESOURCES = REPOSITORY / "soxspipe" / "resources"
DETECTOR_PARAMETERS = RESOURCES / "soxs_detector_parameters.yaml"
DEFAULT_OUT_DIR = RESOURCES / "static_calibrations" / "soxs"
TICKET = "DY-1337"
REASON_HOT = 1
REASON_LOW = 4

# THE PERIODS ARE SEPARATED BY DETECTOR WARM-UPS. EACH HAS TWO NIGHTS, AND P5 HAS NO LONG NIR DARK
NIR_DARK_NIGHTS = {
    "P1": ("2025-05-18", "2025-05-19"),
    "P2": ("2025-11-07", "2025-11-28"),
    "P3": ("2026-01-24", "2026-01-31"),
    "P4": ("2026-05-12", "2026-05-26"),
}
NIR_FLAT_NIGHTS = {
    "P1": ("2025-05-18", "2025-05-19"),
    "P2": ("2025-11-07", "2025-11-28"),
    "P3": ("2026-01-23", "2026-01-24"),
    "P4": ("2026-05-12", "2026-05-26"),
    "P5": ("2026-10-02", "2026-10-09"),
}
VIS_FLAT_NIGHTS = {
    "P1": ("2025-06-13", "2025-06-15"),
    "P2": ("2025-09-15", "2025-10-15"),
    "P3": ("2026-01-22", "2026-01-23"),
    "P4": ("2026-06-08", "2026-07-06"),
    "P5": ("2026-09-15", "2026-10-09"),
}
NIR_REFERENCE_NIGHT = "2026-05-14"
NIR_REFERENCE_EXPTIME = 600.0
VIS_DARK_NIGHT = "2025-05-13"
VIS_DARK_EXPTIME = 600.0
SECONDS_PER_HOUR = 3600.0

NIR_HOT_RATE = 0.1  # e-/s ABOVE THE MEDIAN
NIR_FALLBACK_HOT_RATE = 0.5  # e-/s
GATE_FRACTION = 0.9
VIS_HOT_RATE = 100.0  # e-/hr
LOW_FRACTION = {"NIR": 0.7, "VIS": 0.8}
LOW_SIGMA = 5.0

SLIT_WHEEL_SIMULATED_CARD = "ESO INS NISE SWSIM"
# RAW SOXS FRAMES HOLD THE CARD AS THE STRING 'T', NOT AS A FITS LOGICAL
SLIT_WHEEL_SIMULATED_VALUES = (True, "T")
EXCLUDED_DARK_MIN_EXPTIME = 60.0
MIN_STACK_FRAMES = 3
MIN_LONG_DARK_FRAMES = 5
MIN_LONG_DARK_EXPTIME = 300.0
MAX_FLAT_DARK_EXPTIME = 20.0
MAX_BIAS_FRAMES = 11

# THE NEIGHBORHOOD OF A FLAT PIXEL: LONG ALONG THE SLIT, SHORT ALONG THE DISPERSION SO THE LAMP SPECTRUM SURVIVES
WINDOW_ALONG_SLIT = 7
WINDOW_ALONG_DISPERSION = 3
MIN_FLAT_ELECTRONS = 4000.0
ORDER_EDGE_PIXELS = 3
MEDIAN_NOISE_FACTOR = 1.25
SLIT_AXIS = {"NIR": 0, "VIS": 1}
FLAT_SATURATION_ADU = {"NIR": 3.0e4, "VIS": 0.85 * 65535.0}
CLIP_SIGMA = 5.0
CLIP_ITERATIONS = 3
MAD_TO_SIGMA = 1.4826

HeaderCards = dict[str, tuple[Any, str]]


@dataclass(frozen=True)
class detector:
    """*the detector facts the build needs*

    **Key Arguments:**

    - ``window`` -- the ``rows`` and ``columns`` limits of the science pixels on an unbinned frame
    - ``gain`` -- the gain in e-/ADU
    - ``slitAxis`` -- the array axis that runs along the slit
    - ``saturationAdu`` -- the flat level above which a response is not judged
    """

    window: Mapping[str, Mapping[str, int]]
    gain: float
    slitAxis: int
    saturationAdu: float


@dataclass(frozen=True)
class hot_pixels:
    """*the hot pixels of the NIR map and how the stability gate chose them*

    **Key Arguments:**

    - ``mask`` -- the hot pixels
    - ``candidateCount`` -- how many pixels the 0.1 e-/s rule flags
    - ``gateFraction`` -- the fraction of the candidates that are hot in most periods
    - ``gatePassed`` -- True when the fraction reaches ``GATE_FRACTION``
    """

    mask: np.ndarray
    candidateCount: int
    gateFraction: float
    gatePassed: bool


def is_excluded_dark(header: Mapping[str, Any]) -> bool:
    """*is this one of the long NIR darks taken with the slit wheel simulated (DY-2714)?*"""
    isSimulated = header.get(SLIT_WHEEL_SIMULATED_CARD) in SLIT_WHEEL_SIMULATED_VALUES
    return isSimulated and float(header["EXPTIME"]) >= EXCLUDED_DARK_MIN_EXPTIME


class raw_archive:
    """*the raw frames of a prepared workspace, found through its database and stacked without soxspipe recipes*

    **Key Arguments:**

    - ``root`` -- the workspace folder that holds ``soxspipe.db``. It is only read

    **Usage:**

    ```python
    archive = raw_archive("/path/to/workspace")
    stack, paths = archive.stack(camera, archive.darks("NIR", "2026-05-14", 600.0))
    ```
    """

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)
        self.framesUsed: list[str] = []
        self._isExcludedByPath: dict[str, bool] = {}

    @property
    def checked_darks(self) -> list[str]:
        """*the NIR darks of 60 s or longer whose slit-wheel card was read*"""
        return list(self._isExcludedByPath)

    @property
    def excluded_darks(self) -> list[str]:
        """*the checked darks that were left out (DY-2714)*"""
        return [path for path, isExcluded in self._isExcludedByPath.items() if isExcluded]

    def _is_excluded(self, path: str) -> bool:
        """*read the header of a long NIR dark once and judge it*"""
        from soxspipe.commonutils.fits_headers import read_ccd

        if path not in self._isExcludedByPath:
            header = read_ccd(str(self.root / path), hdu=0, unit="adu").header
            self._isExcludedByPath = {**self._isExcludedByPath, path: is_excluded_dark(header)}
        return self._isExcludedByPath[path]

    def _query(self, columns: str, where: str, parameters: Sequence[Any]) -> list[tuple[Any, ...]]:
        """*select from the raw frames that are not ignored, oldest first*"""
        uri = f"{(self.root / 'soxspipe.db').resolve().as_uri()}?mode=ro"
        # THE COLUMNS AND CONDITIONS ARE FIXED STRINGS OF THIS FILE; EVERY VALUE IS BOUND
        sql = f'select {columns} from raw_frames where ignore=0 and {where} order by "mjd-obs"'  # noqa: S608
        with closing(sqlite3.connect(uri, uri=True)) as connection:
            return connection.execute(sql, parameters).fetchall()

    def darks(self, arm: str, night: str, exptime: float) -> list[str]:
        """*the darks of one night and exposure time, with the excluded NIR darks left out (DY-2714)*"""
        where = '"eso seq arm"=? and "eso dpr type"=\'DARK\' and "night start date"=? and exptime=?'
        paths = [row[0] for row in self._query("filepath", where, (arm, night, exptime))]
        if arm != "NIR" or exptime < EXCLUDED_DARK_MIN_EXPTIME:
            return paths
        return [path for path in paths if not self._is_excluded(path)]

    def _dark_exptimes(self, arm: str, night: str) -> list[float]:
        """*the different exposure times of the darks of one night, shortest first*"""
        where = '"eso seq arm"=? and "eso dpr type"=\'DARK\' and "night start date"=?'
        return sorted({row[0] for row in self._query("exptime", where, (arm, night))})

    def longest_dark_exptime(self, arm: str, night: str) -> float:
        """*the longest exposure time of 300 s or more with at least 5 darks left on the night*"""
        for exptime in reversed(self._dark_exptimes(arm, night)):
            if exptime >= MIN_LONG_DARK_EXPTIME and len(self.darks(arm, night, exptime)) >= MIN_LONG_DARK_FRAMES:
                return exptime
        raise ValueError(f"{arm} {night} has no set of {MIN_LONG_DARK_FRAMES} long darks")

    def flat_darks(self, night: str, exptime: float) -> list[str]:
        """*the short NIR darks of the night whose exposure time is nearest that of a flat*"""
        usable = [e for e in self._dark_exptimes("NIR", night) if e <= MAX_FLAT_DARK_EXPTIME]
        if not usable:
            raise ValueError(f"NIR {night} has no short dark for its flats")
        return self.darks("NIR", night, min(usable, key=lambda e: abs(e - exptime)))

    def biases(self, night: str) -> list[str]:
        """*the first VIS 1x1 bias frames of the night*"""
        where = "\"eso seq arm\"='VIS' and \"eso dpr type\"='BIAS' and \"night start date\"=? and binning='1x1'"
        return [row[0] for row in self._query("filepath", where, (night,))][:MAX_BIAS_FRAMES]

    def flat_groups(self, arm: str, night: str) -> dict[tuple[float, str], list[str]]:
        """*the slit lamp flats of the night, grouped by exposure time and slit, with groups under 3 frames left out*"""
        where = (
            '"eso seq arm"=? and "eso dpr type"=\'LAMP,FLAT\' and "eso dpr tech"=\'ECHELLE,SLIT\' '
            'and "night start date"=?'
        )
        if arm == "VIS":
            where += " and binning='1x1'"
        groups: dict[tuple[float, str], list[str]] = {}
        for filepath, exptime, slit in self._query("filepath, exptime, slit", where, (arm, night)):
            groups.setdefault((exptime, slit), []).append(filepath)
        return {key: groups[key] for key in sorted(groups) if len(groups[key]) >= MIN_STACK_FRAMES}

    def stack(self, camera: detector, paths: Sequence[str]) -> tuple[np.ndarray, list[str]]:
        """*the median of the trimmed frames*

        **Key Arguments:**

        - ``camera`` -- the detector the frames come from
        - ``paths`` -- the frame paths of the database, relative to the workspace

        **Return:**

        - ``stack`` -- the median image in ADU, on the science pixels
        - ``paths`` -- the paths that went into it

        **Raises:**

        - ``ValueError`` -- if there are fewer than 3 frames, or if a pixel of the median is not finite. Such a pixel
          fails every threshold, so it would pass as good
        """
        from soxspipe.commonutils.fits_headers import read_ccd
        from soxspipe.commonutils.prescan_read_noise import binned_window

        if len(paths) < MIN_STACK_FRAMES:
            raise ValueError(f"{len(paths)} frame(s) left for a stack that needs {MIN_STACK_FRAMES}: {list(paths)}")
        rowStart, rowEnd, colStart, colEnd = binned_window(camera.window, [1, 1])
        images = []
        for path in paths:
            frame = read_ccd(str(self.root / path), hdu=0, unit="adu")
            images.append(np.asarray(frame.data[rowStart:rowEnd, colStart:colEnd], dtype=np.float32))
        median = np.median(np.array(images), axis=0).astype(np.float32)
        nonFiniteCount = int(np.count_nonzero(~np.isfinite(median)))
        if nonFiniteCount:
            raise ValueError(f"{nonFiniteCount} non-finite pixel(s) in the stack of {list(paths)}")
        # A FRAME CAN SERVE TWO STACKS, SO EACH PATH IS KEPT ONCE
        self.framesUsed = list(dict.fromkeys([*self.framesUsed, *paths]))
        return median, list(paths)


def clipped_median(values: np.ndarray) -> float:
    """*the median after 3 rounds of clipping at 5 sigma (from the median absolute deviation)*"""
    kept = values[np.isfinite(values)]
    for _ in range(CLIP_ITERATIONS):
        median = np.median(kept)
        sigma = MAD_TO_SIGMA * np.median(np.abs(kept - median))
        if sigma == 0:
            break
        kept = kept[np.abs(kept - median) < CLIP_SIGMA * sigma]
    return float(np.median(kept))


def both_nights(
    periods: Mapping[str, Sequence[str]],
    flaggedByNight: Mapping[str, np.ndarray],
    measuredByNight: Mapping[str, np.ndarray] | None = None,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """*per period, the pixels flagged on every night and the pixels measured on every night*

    ``measuredByNight`` is *None* when every pixel is measured, as in a dark.
    """
    pairs = []
    for nights in periods.values():
        flagged = np.logical_and.reduce([flaggedByNight[night] for night in nights])
        if measuredByNight is None:
            measured = np.ones(flagged.shape, dtype=bool)
        else:
            measured = np.logical_and.reduce([measuredByNight[night] for night in nights])
        pairs.append((flagged, measured))
    return pairs


def flagged_in_most_periods(periods: Sequence[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """*the pixels flagged in more than half of the periods that measured them, with at least two measured*

    **Key Arguments:**

    - ``periods`` -- one pair per period: the flagged pixels and the measured pixels

    **Return:**

    - ``mask`` -- the pixels that pass
    """
    flaggedCount = np.sum([flagged & measured for flagged, measured in periods], axis=0)
    measuredCount = np.sum([measured for _, measured in periods], axis=0)
    return (measuredCount >= 2) & (flaggedCount * 2 > measuredCount)


def select_hot_pixels(
    referenceRate: np.ndarray, rateByNight: Mapping[str, np.ndarray], periods: Mapping[str, Sequence[str]]
) -> hot_pixels:
    """*apply the 0.1 e-/s rule, gate it on its stability, and fall back to the 0.5 e-/s rule when the gate fails*

    **Key Arguments:**

    - ``referenceRate`` -- the dark rate (e-/s) of the reference stack
    - ``rateByNight`` -- the dark rate (e-/s) of each night of the periods
    - ``periods`` -- the nights of each period

    **Return:**

    - ``hot`` -- the hot pixels and the gate result

    **Raises:**

    - ``ValueError`` -- if the reference has no candidate pixel
    """
    candidates = referenceRate - clipped_median(referenceRate) > NIR_HOT_RATE
    if not candidates.any():
        raise ValueError(f"no pixel of the reference dark is more than {NIR_HOT_RATE} e-/s above its median")
    hotByNight = {night: rate - clipped_median(rate) > NIR_HOT_RATE for night, rate in rateByNight.items()}
    isStable = flagged_in_most_periods(both_nights(periods, hotByNight))
    gateFraction = float(isStable[candidates].mean())
    gatePassed = gateFraction >= GATE_FRACTION
    if gatePassed:
        mask = candidates
    else:
        fallbackByNight = {night: rate >= NIR_FALLBACK_HOT_RATE for night, rate in rateByNight.items()}
        mask = flagged_in_most_periods(both_nights(periods, fallbackByNight))
    return hot_pixels(mask=mask, candidateCount=int(candidates.sum()), gateFraction=gateFraction, gatePassed=gatePassed)


def flat_response(
    flat: np.ndarray, frameCount: int, gain: float, slitAxis: int, saturationAdu: float
) -> tuple[np.ndarray, np.ndarray]:
    """*the response of each flat pixel relative to the median of its 7 x 3 pixel neighborhood*

    **Key Arguments:**

    - ``flat`` -- the stacked flat in ADU, with its bias or dark removed
    - ``frameCount`` -- how many frames went into the stack
    - ``gain`` -- the gain in e-/ADU
    - ``slitAxis`` -- the array axis that runs along the slit
    - ``saturationAdu`` -- the level above which a response is not judged

    **Return:**

    - ``response`` -- the response, NaN where it is not judged: under 4000 e- in the stack, within 3 pixels of the
      edge of the lit order along the slit, or at saturation
    - ``noise`` -- the expected 1 sigma noise of the response, NaN at the same pixels
    """
    from scipy import ndimage

    size = [WINDOW_ALONG_DISPERSION, WINDOW_ALONG_DISPERSION]
    size[slitAxis] = WINDOW_ALONG_SLIT
    smooth = ndimage.median_filter(flat, size=size, mode="nearest")
    electrons = np.clip(smooth, 0, None) * gain * frameCount
    erosion = [1, 1]
    erosion[slitAxis] = 2 * ORDER_EDGE_PIXELS + 1
    isInsideOrder = ndimage.binary_erosion(electrons >= MIN_FLAT_ELECTRONS, structure=np.ones(erosion, dtype=bool))
    isJudged = isInsideOrder & (smooth < saturationAdu)
    response = np.full(flat.shape, np.nan, dtype=np.float32)
    noise = np.full(flat.shape, np.nan, dtype=np.float32)
    response[isJudged] = flat[isJudged] / smooth[isJudged]
    noise[isJudged] = MEDIAN_NOISE_FACTOR / np.sqrt(electrons[isJudged])
    return response, noise


def least_noisy(groups: Sequence[tuple[np.ndarray, np.ndarray]]) -> tuple[np.ndarray, np.ndarray]:
    """*join the (response, noise) pairs of the flat groups, each pixel from the group with the lowest noise there*"""
    response, noise = groups[0]
    for otherResponse, otherNoise in groups[1:]:
        isBetter = np.isfinite(otherNoise) & ~(noise <= otherNoise)
        response = np.where(isBetter, otherResponse, response)
        noise = np.where(isBetter, otherNoise, noise)
    return response, noise


def night_response(archive: raw_archive, arm: str, camera: detector, night: str) -> tuple[np.ndarray, np.ndarray]:
    """*the flat response of one night and its noise, from every lamp-flat group of the night*

    **Key Arguments:**

    - ``archive`` -- the raw frames
    - ``arm`` -- ``NIR`` or ``VIS``. A VIS flat has its bias removed, a NIR flat the dark nearest in exposure time
    - ``camera`` -- the detector of the arm
    - ``night`` -- the night start date

    **Return:**

    - ``response`` -- the response, NaN where no group could judge it
    - ``noise`` -- its 1 sigma noise

    **Raises:**

    - ``ValueError`` -- if the night has no lamp-flat group
    """
    groups = archive.flat_groups(arm, night)
    if not groups:
        raise ValueError(f"{arm} {night} has no lamp-flat group of {MIN_STACK_FRAMES} frames")
    bias = archive.stack(camera, archive.biases(night))[0] if arm == "VIS" else None
    responses = []
    for (exptime, _), paths in groups.items():
        flat, used = archive.stack(camera, paths)
        background = bias if bias is not None else archive.stack(camera, archive.flat_darks(night, exptime))[0]
        responses.append(
            flat_response(flat - background, len(used), camera.gain, camera.slitAxis, camera.saturationAdu)
        )
    return least_noisy(responses)


def low_response(response: np.ndarray, noise: np.ndarray, fraction: float) -> np.ndarray:
    """*the pixels whose response is below the fraction, with a deficit above 5 sigma*"""
    with np.errstate(invalid="ignore"):
        return (response < fraction) & ((1 - response) > LOW_SIGMA * noise)


def select_low_pixels(
    archive: raw_archive, arm: str, camera: detector, periods: Mapping[str, Sequence[str]]
) -> np.ndarray:
    """*the pixels of low flat response on both nights of most periods*"""
    lowByNight = {}
    measuredByNight = {}
    for nights in periods.values():
        for night in nights:
            response, noise = night_response(archive, arm, camera, night)
            lowByNight[night] = low_response(response, noise, LOW_FRACTION[arm])
            measuredByNight[night] = np.isfinite(response)
            print(f"{arm} flats {night}: {int(lowByNight[night].sum())} low-response pixels")
    return flagged_in_most_periods(both_nights(periods, lowByNight, measuredByNight))


def bin_mask(mask: np.ndarray, binx: int, biny: int) -> np.ndarray:
    """*bin a 1x1 mask: a binned pixel is bad when any pixel under it is bad*

    The science pixels start at column 50 of an unbinned frame and at column 50 / ``binx`` of a binned one, so the
    first binned pixel covers the first ``binx`` pixels of the 1x1 map.

    **Key Arguments:**

    - ``mask`` -- the 1x1 mask
    - ``binx`` -- the binning of NAXIS1, the columns
    - ``biny`` -- the binning of NAXIS2, the rows

    **Return:**

    - ``binned`` -- the binned mask
    """
    rows, cols = mask.shape
    return mask.reshape(rows // biny, biny, cols // binx, binx).any(axis=(1, 3))


def write_map(
    path: Path, hot: np.ndarray, low: np.ndarray, cards: HeaderCards, history: Sequence[str], buildDate: str
) -> None:
    """*write one bad-pixel map with its reason image and its provenance*

    **Key Arguments:**

    - ``path`` -- the FITS file to write. An existing file is replaced
    - ``hot`` -- the hot pixels
    - ``low`` -- the low-response pixels
    - ``cards`` -- the ``BPM`` header cards, as keyword to (value, comment)
    - ``history`` -- the ``HISTORY`` lines
    - ``buildDate`` -- the build date, ``YYYY-MM-DD``
    """
    from astropy.io import fits

    isBad = hot | low
    primary = fits.PrimaryHDU(isBad.astype(np.float32))
    header = primary.header
    header["BUNIT"] = "adu"
    header["DATE"] = (buildDate, "date this map was built")
    header["TICKET"] = (TICKET, "the ticket that defines this map")
    header["BUILDER"] = ("tools/build_soxs_bad_pixel_maps.py", "script that built this map")
    header["NBADPIX"] = (int(isBad.sum()), "flagged pixels")
    header["NHOT"] = (int(hot.sum()), "hot pixels")
    header["NLOW"] = (int(low.sum()), "low-response pixels")
    for keyword, (value, comment) in cards.items():
        header[f"HIERARCH BPM {keyword}"] = (value, comment)
    for line in history:
        header.add_history(line)
    reason = fits.ImageHDU((hot * REASON_HOT + low * REASON_LOW).astype(np.uint8), name="REASON")
    reason.header["BIT1"] = ("hot", "dark rate passes the hot rule")
    reason.header["BIT4"] = ("low", "flat response below the low threshold")
    fits.HDUList([primary, reason]).writeto(path, overwrite=True, checksum=True)
    print(f"wrote {int(isBad.sum())} bad pixels to {path}")


def low_cards(arm: str) -> HeaderCards:
    """*the header cards of the low-response rule of an arm*"""
    return {
        "LOW FRAC": (LOW_FRACTION[arm], "low: flat response below this"),
        "LOW SIG": (LOW_SIGMA, "low: and deficit above this many sigma"),
        "LOW MIN E": (MIN_FLAT_ELECTRONS, "[e-] smallest flat signal judged"),
        "RULE": ("both nights, most periods", "when a pixel is flagged"),
    }


def night_lines(label: str, periods: Mapping[str, Sequence[str]]) -> list[str]:
    """*one line per period with its input nights*"""
    return [f"{label} {period}: {' '.join(nights)}" for period, nights in periods.items()]


def build_nir_map(
    archive: raw_archive, camera: detector, outDir: Path, names: Mapping[str, str], buildDate: str
) -> None:
    """*build and write the NIR map*"""
    reference, referencePaths = archive.stack(camera, archive.darks("NIR", NIR_REFERENCE_NIGHT, NIR_REFERENCE_EXPTIME))
    rateByNight = {}
    history = [f"hot candidates: {len(referencePaths)} x {NIR_REFERENCE_EXPTIME:g} s darks of {NIR_REFERENCE_NIGHT}"]
    for period, nights in NIR_DARK_NIGHTS.items():
        for night in nights:
            exptime = archive.longest_dark_exptime("NIR", night)
            stack, paths = archive.stack(camera, archive.darks("NIR", night, exptime))
            rateByNight[night] = stack * camera.gain / exptime
            history.append(f"darks {period}: {len(paths)} x {exptime:g} s of {night}")
    hot = select_hot_pixels(reference * camera.gain / NIR_REFERENCE_EXPTIME, rateByNight, NIR_DARK_NIGHTS)
    print(
        f"stability gate: {hot.gateFraction:.4f} of {hot.candidateCount} pixels above {NIR_HOT_RATE} e-/s are hot in "
        f"most periods, {GATE_FRACTION} needed: {'passed' if hot.gatePassed else 'failed'}"
    )
    low = select_low_pixels(archive, "NIR", camera, NIR_FLAT_NIGHTS)
    if hot.gatePassed:
        hotCard = (NIR_HOT_RATE, "[e-/s] hot: dark rate this far above the median")
    else:
        hotCard = (NIR_FALLBACK_HOT_RATE, "[e-/s] hot: dark rate of at least this")
    checkedCount, excludedCount = len(archive.checked_darks), len(archive.excluded_darks)
    cards: HeaderCards = {
        "HOT RATE": hotCard,
        "GATE RATE": (NIR_HOT_RATE, "[e-/s] above the median: the gated hot rule"),
        "GATE N": (hot.candidateCount, "pixels above the gated rate"),
        "GATE FRAC": (round(hot.gateFraction, 4), "fraction of them hot in most periods"),
        "GATE MIN": (GATE_FRACTION, "fraction the gated rule needs"),
        "GATE PASS": (hot.gatePassed, "if F, the fallback rate is HOT RATE"),
        "DARK CHECKED": (checkedCount, "NIR darks >= 60 s checked for SWSIM = T"),
        "DARK EXCLUDED": (excludedCount, "of them left out (DY-2714)"),
        **low_cards("NIR"),
    }
    history += night_lines("flats and their darks", NIR_FLAT_NIGHTS)
    history.append(
        f"{excludedCount} of {checkedCount} NIR darks of 60 s or longer left out for ESO INS NISE SWSIM = T (DY-2714)"
    )
    write_map(outDir / names["1x1"], hot.mask, low, cards, history, buildDate)


def build_vis_maps(
    archive: raw_archive, camera: detector, outDir: Path, names: Mapping[str, str], buildDate: str
) -> None:
    """*build the VIS 1x1 map and write it with its binned forms*"""
    dark, darkPaths = archive.stack(camera, archive.darks("VIS", VIS_DARK_NIGHT, VIS_DARK_EXPTIME))
    bias, _ = archive.stack(camera, archive.biases(VIS_DARK_NIGHT))
    hot = (dark - bias) * camera.gain / VIS_DARK_EXPTIME * SECONDS_PER_HOUR > VIS_HOT_RATE
    low = select_low_pixels(archive, "VIS", camera, VIS_FLAT_NIGHTS)
    history = [
        f"darks and biases: {len(darkPaths)} x {VIS_DARK_EXPTIME:g} s of {VIS_DARK_NIGHT}",
        *night_lines("flats and biases", VIS_FLAT_NIGHTS),
    ]
    for binning, name in names.items():
        binx, biny = (int(factor) for factor in binning.split("x"))
        cards: HeaderCards = {
            "HOT RATE": (VIS_HOT_RATE, "[e-/hr] hot: dark rate above this"),
            **low_cards("VIS"),
            "BINNING": (binning, "binned from the 1x1 map, any bad pixel"),
        }
        write_map(outDir / name, bin_mask(hot, binx, biny), bin_mask(low, binx, biny), cards, history, buildDate)


def parse_arguments(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """*read the command line*

    **Key Arguments:**

    - ``argv`` -- the arguments. Default *None*, which reads ``sys.argv``

    **Return:**

    - ``args`` -- the parsed arguments
    """
    parser = argparse.ArgumentParser(description="Build the SOXS bad-pixel maps from archive calibrations.")
    parser.add_argument("--archive", required=True, help="prepared workspace with the raw frames (read only)")
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR), help="folder to write the maps to")
    parser.add_argument("--date", default=date.today().isoformat(), help="build date for the headers, YYYY-MM-DD")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """*build every SOXS bad-pixel map*

    **Key Arguments:**

    - ``argv`` -- the arguments. Default *None*, which reads ``sys.argv``

    **Return:**

    - ``status`` -- 0
    """
    import astropy
    import yaml

    # ONE UNIT NOTICE PER RAW FRAME WOULD BURY THE COUNTS
    astropy.log.setLevel("WARNING")
    args = parse_arguments(argv)
    parameters = yaml.safe_load(DETECTOR_PARAMETERS.read_text())
    archive = raw_archive(args.archive)
    for arm, build in (("NIR", build_nir_map), ("VIS", build_vis_maps)):
        camera = detector(
            window=parameters[arm]["science-pixels"],
            gain=float(parameters[arm]["gain"]),
            slitAxis=SLIT_AXIS[arm],
            saturationAdu=FLAT_SATURATION_ADU[arm],
        )
        build(archive, camera, Path(args.out_dir), parameters[arm]["bad-pixel map"], args.date)
    print(
        f"stacked {len(archive.framesUsed)} different frames, every stack finite; left out "
        f"{len(archive.excluded_darks)} of {len(archive.checked_darks)} long NIR darks"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
