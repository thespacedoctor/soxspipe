#!/usr/bin/env python
"""*find the wavelength where the S/N of the UV-VIS and the NIR merged spectra cross*

This is a developer tool for DY-2379. It is not part of a reduction and not in the soxspipe command line. It checks the
`join-wavelength-nm` setting of `soxs-join` against the data.

**Method**

1. Read the `WAVE`, `FLUX`, `ERR` and `QUAL` columns of each merged spectrum (`_SPECTRUM` file, HDU 1; `FLUX_COUNTS`
   and `ERR_COUNTS` when the spectrum is uncalibrated and has no `FLUX`). A bin is used
   when its flux is finite, its error is above 0 and `QUAL` is 0.
2. The overlap is the wavelength range that both arms cover. A grid with a step of 0.5 nm, on multiples of 0.5 nm,
   runs across it.
3. The S/N of a bin is `FLUX / ERR`. The smoothed S/N at a grid point is the median of the S/N of the used bins of the
   arm within `smooth-nm` (full width, 4 nm by default) of that point. The window must be full: a grid point whose
   window runs past the first or last used bin of an arm, or holds fewer than 5 bins, is left out. A half window at the
   end of an arm would hold the bins on one side only and bias the median. The usable grid therefore stops
   `smooth-nm / 2` short of each end of the overlap. The UV-VIS arm ends at about 850 nm and the crossover lies within
   5 nm of that end, so a window of 10 nm cannot reach it: it finds a crossover in a few observations only. The default
   of 4 nm (6 nm gives the same answer within 0.2 nm) is the window that the measurement of the join wavelength used.
4. The two arms have different bin widths (the grid steps of `soxs_detector_parameters.yaml`: 17.83 km/s in VIS and
   13.16 km/s in NIR), so the S/N of one bin is not the S/N of one unit of spectrum. The script therefore gives two
   measures. "Per bin" is `FLUX / ERR` as it stands. "Per 50 km/s" multiplies each bin S/N by `sqrt(50 / step)`, where
   `step` is the median velocity step of the used bins of the arm, read from the spectrum itself. It assumes that
   neighbouring bins are independent, which is an approximation: the merged spectra are resampled. Sums of S/N across
   arms are only fair per 50 km/s, so the loss and the best cut of that measure are the ones to use.
5. The difference `NIR - VIS` of the smoothed S/N is followed along the grid. Telluric bands and order edges can make
   it cross zero more than once. The crossover is the **sustained crossing**: the last grid point where the NIR S/N is
   not above the VIS S/N, linearly interpolated to the next grid point. A grid point where the two are equal is
   skipped, and the crossing is interpolated between its neighbours, exactly as for the list of crossings. From there
   to the end of the overlap the NIR is better. Every crossing is also reported. When the NIR is above the VIS
   everywhere, or the VIS is above the NIR everywhere, or the NIR is below the VIS at the end of the overlap, there is
   no crossover and the status says which. A difference that only touches zero is not a crossing.

A second measure does not depend on how many times the curves cross. The best cut is the wavelength that maximises the
summed smoothed S/N of a joined spectrum that takes the UV-VIS bins below it and the NIR bins above it. The loss at the
cut is the fraction of that sum that a cut at `cut-nm` gives away.

The script also gives the smoothed S/N of each arm, and the loss, at the cut, for both measures. The cut (`cut-nm`)
is 844.78 nm by default, the `join-wavelength-nm` of the `soxs-join` block of `soxs_default_settings.yaml`. A cut
outside
the overlap gives *nan* for the arm that does not cover it. Each pair of files is one observation: the UV-VIS spectrum
first, then the NIR spectrum. With several pairs it prints the median crossover and its scatter (1.4826 times the median
absolute deviation).

**Usage**

```bash
python tools/measure_join_crossover.py vis_SPECTRUM.fits nir_SPECTRUM.fits
python tools/measure_join_crossover.py a_vis.fits a_nir.fits b_vis.fits b_nir.fits --plot-dir figures
```

Exit status is 0 when the table was printed and 2 when the input could not be used.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import measurement_common as common
import numpy as np
import numpy.typing as npt
from astropy.io import fits
from measurement_common import ToolError

LIGHT_SPEED_KMS = 299792.458
REFERENCE_STEP_KMS = 50.0
GRID_STEP_NM = 0.5
# A FULL WINDOW OF 4 nm REACHES TO 2 nm FROM THE END OF THE UV-VIS ARM (ABOUT 850 nm), WHERE THE CROSSOVER IS
DEFAULT_SMOOTH_NM = 4.0
# THE join-wavelength-nm OF THE soxs-join BLOCK OF soxs_default_settings.yaml (A TEST CHECKS THEY AGREE)
DEFAULT_CUT_NM = 844.78
MIN_BINS = 5
MAD_SCALE = 1.4826
SPECTRUM_HDU = 1
COLUMNS = ("WAVE", "FLUX", "ERR", "QUAL")

STATUS_CROSSOVER = "crossover"
STATUS_NIR_ABOVE = "nir_above_throughout"
STATUS_VIS_ABOVE = "vis_above_throughout"
STATUS_NIR_BELOW_AT_END = "nir_below_at_overlap_end"

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class Spectrum:
    """*the columns of one merged spectrum that the measurement reads*

    **Key Arguments:**

    - ``wave`` -- the bin centres (nm), in increasing order
    - ``flux`` -- the flux
    - ``err`` -- the error of the flux
    - ``qual`` -- the quality bits of each bin. A bin is used only when its quality is 0, so a bin with a quality that
      is not a number is left out
    """

    wave: FloatArray
    flux: FloatArray
    err: FloatArray
    qual: npt.NDArray[np.number]


@dataclass(frozen=True)
class Crossover:
    """*the S/N crossover of one pair of spectra*

    **Key Arguments:**

    - ``status`` -- ``crossover``, ``nir_above_throughout``, ``vis_above_throughout`` or ``nir_below_at_overlap_end``
    - ``crossoverNm`` -- the sustained crossing (nm), or *None* when ``status`` is not ``crossover``
    - ``crossingsNm`` -- every wavelength where the two smoothed curves cross
    - ``bestCutNm`` -- the cut (nm) that maximises the summed smoothed S/N of the joined spectrum
    - ``lossAtCut`` -- the fraction of that best sum that a cut at ``cutNm`` gives away
    - ``visSnrAtCut`` -- the smoothed UV-VIS S/N at the cut, *nan* when the arm has too few bins there
    - ``nirSnrAtCut`` -- the smoothed NIR S/N at the cut
    - ``grid`` -- the wavelengths (nm) of the smoothed curves
    - ``visSnr`` -- the smoothed UV-VIS S/N on the grid
    - ``nirSnr`` -- the smoothed NIR S/N on the grid
    """

    status: str
    crossoverNm: float | None
    crossingsNm: tuple[float, ...]
    bestCutNm: float
    lossAtCut: float
    visSnrAtCut: float
    nirSnrAtCut: float
    grid: FloatArray
    visSnr: FloatArray
    nirSnr: FloatArray


def _used_bins(spectrum: Spectrum) -> npt.NDArray[np.bool_]:
    """*flag the bins with a finite flux, a positive error and no quality bit*"""
    isFinite = np.isfinite(spectrum.flux) & np.isfinite(spectrum.err) & np.isfinite(spectrum.wave)
    return isFinite & (spectrum.err > 0) & (spectrum.qual == 0)


def _velocity_step_kms(wave: FloatArray) -> float:
    """*the median velocity step of a wavelength array (km/s)*"""
    return float(np.median(LIGHT_SPEED_KMS * np.diff(np.log(wave))))


def smoothed_snr(spectrum: Spectrum, points: FloatArray, smoothNm: float, normalise: bool = False) -> FloatArray:
    """*the running-median S/N of a spectrum at some wavelengths*

    **Key Arguments:**

    - ``spectrum`` -- the merged spectrum
    - ``points`` -- the wavelengths (nm) to evaluate at
    - ``smoothNm`` -- the full width (nm) of the median window
    - ``normalise`` -- *True* to scale the S/N of each bin to ``REFERENCE_STEP_KMS``

    **Return:**

    - ``snr`` -- the smoothed S/N at each point. *nan* where the window runs past the first or last used bin of the
      arm (a half window holds the bins on one side of the point only, which biases the median of a falling or rising
      S/N), and where fewer than ``MIN_BINS`` used bins fall in it

    **Usage:**

    ```python
    snr = smoothed_snr(spectrum, np.arange(795.0, 850.0, 0.5), 10.0)
    ```
    """
    used = _used_bins(spectrum)
    wave = spectrum.wave[used]
    snr = spectrum.flux[used] / spectrum.err[used]
    if normalise and wave.size > 1:
        snr = snr * np.sqrt(REFERENCE_STEP_KMS / _velocity_step_kms(wave))
    lower = np.searchsorted(wave, points - smoothNm / 2.0, side="left")
    upper = np.searchsorted(wave, points + smoothNm / 2.0, side="right")
    result = np.full(points.shape, np.nan)
    if wave.size == 0:
        return result
    isFullWindow = (points - smoothNm / 2.0 >= wave[0]) & (points + smoothNm / 2.0 <= wave[-1])
    for index, (start, stop) in enumerate(zip(lower, upper, strict=True)):
        if isFullWindow[index] and stop - start >= MIN_BINS:
            result[index] = np.median(snr[start:stop])
    return result


def _overlap(vis: Spectrum, nir: Spectrum) -> tuple[float, float]:
    """*the wavelength range (nm) that the used bins of both arms cover*

    **Raises:**

    - ``ToolError`` -- if the arms have no used bins, or their ranges do not overlap
    """
    visWave = vis.wave[_used_bins(vis)]
    nirWave = nir.wave[_used_bins(nir)]
    if visWave.size == 0 or nirWave.size == 0:
        raise ToolError("an arm has no usable bin")
    lower = max(visWave.min(), nirWave.min())
    upper = min(visWave.max(), nirWave.max())
    if upper <= lower:
        raise ToolError(
            f"the arms have no overlap: UV-VIS {visWave.min():.1f} to {visWave.max():.1f} nm, "
            f"NIR {nirWave.min():.1f} to {nirWave.max():.1f} nm"
        )
    return float(lower), float(upper)


def _crossings(grid: FloatArray, difference: FloatArray) -> tuple[float, ...]:
    """*every wavelength where the difference changes sign, linearly interpolated between grid points*

    A grid point where the difference is exactly 0 is skipped, so the crossing is interpolated between the nearest
    points on each side. A difference that touches 0 and returns to the same sign is not a crossing.
    """
    nonzero = np.flatnonzero(difference != 0)
    found = []
    for before, after in zip(nonzero[:-1], nonzero[1:], strict=True):
        first, second = difference[before], difference[after]
        if first * second < 0:
            found.append(float(grid[before] + (grid[after] - grid[before]) * first / (first - second)))
    return tuple(found)


def _sustained_crossover(grid: FloatArray, difference: FloatArray) -> tuple[str, float | None]:
    """*the status and the wavelength after which the NIR S/N stays above the VIS S/N to the end of the grid*

    The wavelength is the last entry of ``_crossings``, so a grid point where the difference is 0 is skipped and the
    crossing is interpolated between its neighbours. A difference that only touches 0 does not count as the NIR
    being below the VIS.
    """
    if not (difference > 0).any():
        return STATUS_VIS_ABOVE, None
    if not (difference < 0).any():
        return STATUS_NIR_ABOVE, None
    if difference[np.flatnonzero(difference != 0)[-1]] < 0:
        return STATUS_NIR_BELOW_AT_END, None
    return STATUS_CROSSOVER, _crossings(grid, difference)[-1]


def _best_cut(grid: FloatArray, visSnr: FloatArray, nirSnr: FloatArray, cutNm: float) -> tuple[float, float]:
    """*the cut that maximises the summed S/N of the joined spectrum, and the fraction a cut at* ``cutNm`` *loses*

    **Key Arguments:**

    - ``grid`` -- the wavelengths (nm) of the smoothed curves. These are the grid points where both arms have a value.
      They can have gaps, and a gap adds nothing to either sum
    - ``visSnr`` -- the smoothed UV-VIS S/N on the grid
    - ``nirSnr`` -- the smoothed NIR S/N on the grid
    - ``cutNm`` -- the cut (nm) to measure the loss of

    **Return:**

    - ``bestCutNm`` -- the best cut: half way between two grid points, or the first or last grid point
    - ``lossAtCut`` -- ``(best sum - sum at cutNm) / best sum``, or *nan* when the best sum is not positive
    """
    # TOTAL[k] IS THE SUM WHEN THE UV-VIS TAKES THE FIRST k GRID POINTS AND THE NIR THE REST
    total = np.concatenate(([0.0], np.cumsum(visSnr))) + np.concatenate((np.cumsum(nirSnr[::-1])[::-1], [0.0]))
    edges = np.concatenate(([grid[0]], (grid[:-1] + grid[1:]) / 2.0, [grid[-1]]))
    best = int(np.argmax(total))
    if total[best] <= 0:
        return float(edges[best]), float("nan")
    atCut = total[int(np.searchsorted(grid, cutNm, side="left"))]
    return float(edges[best]), float((total[best] - atCut) / total[best])


def find_crossover(
    vis: Spectrum,
    nir: Spectrum,
    smoothNm: float = DEFAULT_SMOOTH_NM,
    cutNm: float = DEFAULT_CUT_NM,
    normalise: bool = False,
) -> Crossover:
    """*find the wavelength where the NIR S/N rises above the UV-VIS S/N in the overlap of two spectra*

    **Key Arguments:**

    - ``vis`` -- the UV-VIS merged spectrum
    - ``nir`` -- the NIR merged spectrum
    - ``smoothNm`` -- the full width (nm) of the running median of the S/N
    - ``cutNm`` -- the wavelength (nm) to report the S/N of each arm at
    - ``normalise`` -- *True* to compare the S/N per ``REFERENCE_STEP_KMS`` instead of the S/N per bin

    **Return:**

    - ``crossover`` -- the ``Crossover``. See the module docstring for how the crossing is chosen

    **Raises:**

    - ``ToolError`` -- if the arms do not overlap, or the overlap holds no grid point with enough bins in both arms

    **Usage:**

    ```python
    result = find_crossover(vis, nir, smoothNm=4.0, cutNm=844.78)
    ```
    """
    lower, upper = _overlap(vis, nir)
    grid = np.arange(np.ceil(lower / GRID_STEP_NM) * GRID_STEP_NM, upper, GRID_STEP_NM)
    visSnr = smoothed_snr(vis, grid, smoothNm, normalise)
    nirSnr = smoothed_snr(nir, grid, smoothNm, normalise)
    isValid = np.isfinite(visSnr) & np.isfinite(nirSnr)
    if not isValid.any():
        raise ToolError(f"the overlap {lower:.1f} to {upper:.1f} nm holds no point with {MIN_BINS} bins in both arms")
    cut = np.array([cutNm])
    visAtCut = float(smoothed_snr(vis, cut, smoothNm, normalise)[0])
    nirAtCut = float(smoothed_snr(nir, cut, smoothNm, normalise)[0])
    difference = nirSnr[isValid] - visSnr[isValid]
    status, crossoverNm = _sustained_crossover(grid[isValid], difference)
    bestCutNm, lossAtCut = _best_cut(grid[isValid], visSnr[isValid], nirSnr[isValid], cutNm)
    return Crossover(
        status,
        crossoverNm,
        _crossings(grid[isValid], difference),
        bestCutNm,
        lossAtCut,
        visAtCut,
        nirAtCut,
        grid,
        visSnr,
        nirSnr,
    )


def summarise(values: Sequence[float]) -> tuple[float, float]:
    """*the median of some values and their scatter, 1.4826 times the median absolute deviation*

    **Key Arguments:**

    - ``values`` -- the values

    **Return:**

    - ``median`` -- the median
    - ``scatter`` -- the robust standard deviation

    **Usage:**

    ```python
    median, scatter = summarise([815.0, 820.0, 825.0])
    ```
    """
    array = np.asarray(values, dtype=float)
    median = float(np.median(array))
    return median, MAD_SCALE * float(np.median(np.abs(array - median)))


def _flux_columns(names: Sequence[str], path: Path) -> tuple[str, str]:
    """*the flux and error column names of a merged spectrum: the calibrated pair, or the count pair when it has none*

    **Raises:**

    - ``ToolError`` -- if the table has neither pair
    """
    for pair in (("FLUX", "ERR"), ("FLUX_COUNTS", "ERR_COUNTS")):
        if all(name in names for name in pair):
            return pair
    raise ToolError(f"{path.name} lacks the column(s) FLUX and ERR, or FLUX_COUNTS and ERR_COUNTS")


def read_spectrum(path: Path) -> Spectrum:
    """*read the table of a merged spectrum*

    **Key Arguments:**

    - ``path`` -- the ``_SPECTRUM`` file. An uncalibrated spectrum has ``FLUX_COUNTS`` and ``ERR_COUNTS`` in place of
      ``FLUX`` and ``ERR``, and the script reads those

    **Return:**

    - ``spectrum`` -- the ``Spectrum``, sorted by wavelength

    **Raises:**

    - ``ToolError`` -- if the file cannot be read or lacks a column

    **Usage:**

    ```python
    spectrum = read_spectrum(Path("SOXS_VIS_STARE_SPECTRUM.fits"))
    ```
    """
    try:
        with fits.open(path) as hdus:
            data = hdus[SPECTRUM_HDU].data
            names = [str(name).upper() for name in data.columns.names]
            fluxName, errName = _flux_columns(names, path)
            missing = [column for column in ("WAVE", "QUAL") if column not in names]
            if missing:
                raise ToolError(f"{path.name} lacks the column(s) {', '.join(missing)}")
            columns = {
                "WAVE": np.asarray(data["WAVE"]).astype(float),
                "FLUX": np.asarray(data[fluxName]).astype(float),
                "ERR": np.asarray(data[errName]).astype(float),
                "QUAL": np.asarray(data["QUAL"]).astype(float),
            }
    except (OSError, IndexError, AttributeError) as error:
        raise ToolError(f"cannot read {path}: {error}") from error
    order = np.argsort(columns["WAVE"])
    return Spectrum(
        wave=columns["WAVE"][order],
        flux=columns["FLUX"][order],
        err=columns["ERR"][order],
        qual=columns["QUAL"][order],
    )


def plot_pair(label: str, perBin: Crossover, normalised: Crossover, cutNm: float, path: Path) -> None:
    """*draw the smoothed S/N of both arms in the overlap, per bin and per 50 km/s, and save it*

    **Key Arguments:**

    - ``label`` -- the name of the observation
    - ``perBin`` -- the crossover of the S/N per bin
    - ``normalised`` -- the crossover of the S/N per ``REFERENCE_STEP_KMS``
    - ``cutNm`` -- the join wavelength (nm), drawn as a vertical line
    - ``path`` -- the PNG file to write

    **Usage:**

    ```python
    plot_pair("SN2025pht", perBin, normalised, 844.78, Path("sn2025pht.png"))
    ```
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharex=True)
    panels = ((perBin, "S/N per bin"), (normalised, f"S/N per {REFERENCE_STEP_KMS:g} km/s"))
    for axis, (result, ylabel) in zip(axes, panels, strict=True):
        axis.plot(result.grid, result.visSnr, color="tab:blue", label="UV-VIS")
        axis.plot(result.grid, result.nirSnr, color="tab:red", label="NIR")
        axis.axvline(cutNm, color="black", linestyle="--", linewidth=1, label=f"cut {cutNm:g} nm")
        axis.axvline(
            result.bestCutNm,
            color="tab:orange",
            linestyle=":",
            linewidth=1.5,
            label=f"best cut {result.bestCutNm:.1f} nm",
        )
        if result.crossoverNm is not None:
            axis.axvline(
                result.crossoverNm, color="tab:green", linewidth=1.5, label=f"crossover {result.crossoverNm:.1f} nm"
            )
        axis.set_xlabel("Wavelength (nm)")
        axis.set_ylabel(ylabel)
        axis.legend(fontsize=8)
    figure.suptitle(label)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def _format_crossover(result: Crossover) -> str:
    """*the crossover of a result for the table, or* none"""
    return f"{result.crossoverNm:6.1f}" if result.crossoverNm is not None else f"{'none':>6}"


def build_parser() -> argparse.ArgumentParser:
    """*the command-line parser of the script*

    **Return:**

    - ``parser`` -- the argument parser

    **Usage:**

    ```python
    arguments = build_parser().parse_args(argv)
    ```
    """
    parser = argparse.ArgumentParser(description="Find the S/N crossover of the UV-VIS and NIR merged spectra.")
    parser.add_argument("spectra", nargs="+", help="pairs of _SPECTRUM files: the UV-VIS file, then the NIR file")
    parser.add_argument("--smooth-nm", type=float, default=DEFAULT_SMOOTH_NM, help="full width of the running median")
    parser.add_argument("--cut-nm", type=float, default=DEFAULT_CUT_NM, help="join wavelength to report the S/N at")
    parser.add_argument("--plot-dir", type=Path, help="folder to write one PNG of the S/N curves per pair to")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """*measure the crossover of each pair of spectra and print a table*

    **Key Arguments:**

    - ``argv`` -- the command-line arguments. Default the process arguments

    **Return:**

    - ``status`` -- 0 when the table was printed

    **Raises:**

    - ``ToolError`` -- if the files do not make pairs, or a pair cannot be measured

    **Usage:**

    ```python
    status = main(["vis_SPECTRUM.fits", "nir_SPECTRUM.fits"])
    ```
    """
    arguments = build_parser().parse_args(argv)
    if len(arguments.spectra) % 2:
        raise ToolError("give the files in pairs: the UV-VIS spectrum, then the NIR spectrum of the same observation")
    paths = [Path(name).expanduser() for name in arguments.spectra]
    if arguments.plot_dir:
        arguments.plot_dir.mkdir(parents=True, exist_ok=True)
    print(
        f"{'observation':<62} {'cross':>6} {'cross50':>7} {'best':>6} {'best50':>6} "
        f"{'VIS S/N':>7} {'NIR S/N':>7} {'loss':>6} {'VIS S/N50':>9} {'NIR S/N50':>9} {'loss50':>6}  status"
    )
    columns = {"per bin": ([], []), "per 50 km/s": ([], [])}
    for visPath, nirPath in zip(paths[0::2], paths[1::2], strict=True):
        perBin, normalised = _report_pair(visPath, nirPath, arguments)
        for name, result in (("per bin", perBin), ("per 50 km/s", normalised)):
            columns[name][0].append(result.crossoverNm)
            columns[name][1].append(result.bestCutNm)
    _print_summary(columns)
    return 0


def _report_pair(visPath: Path, nirPath: Path, arguments: argparse.Namespace) -> tuple[Crossover, Crossover]:
    """*measure one pair per bin and per 50 km/s, print its row, and write its figure when asked*"""
    vis, nir = read_spectrum(visPath), read_spectrum(nirPath)
    options = {"smoothNm": arguments.smooth_nm, "cutNm": arguments.cut_nm}
    perBin = find_crossover(vis, nir, **options)
    normalised = find_crossover(vis, nir, normalise=True, **options)
    print(
        f"{visPath.name[:62]:<62} {_format_crossover(perBin)} {_format_crossover(normalised):>7} "
        f"{perBin.bestCutNm:6.1f} {normalised.bestCutNm:6.1f} {perBin.visSnrAtCut:7.1f} {perBin.nirSnrAtCut:7.1f} "
        f"{perBin.lossAtCut:6.1%} {normalised.visSnrAtCut:9.1f} {normalised.nirSnrAtCut:9.1f} "
        f"{normalised.lossAtCut:6.1%}  {perBin.status}/{normalised.status}"
    )
    if arguments.plot_dir:
        plot_pair(visPath.name, perBin, normalised, arguments.cut_nm, arguments.plot_dir / f"{visPath.stem}.png")
    return perBin, normalised


def _print_summary(columns: dict[str, tuple[list[float | None], list[float]]]) -> None:
    """*print the median and the scatter of the crossovers and of the best cuts of each measure*"""
    for name, (crossovers, bestCuts) in columns.items():
        found = [value for value in crossovers if value is not None]
        for label, values in (("crossover", found), ("best cut", bestCuts)):
            if not values:
                continue
            median, scatter = summarise(values)
            print(f"median {label} {name}: {median:.1f} nm, scatter {scatter:.1f} nm, {len(values)} observations")


if __name__ == "__main__":
    sys.exit(common.run_main(main, sys.argv[1:]))
