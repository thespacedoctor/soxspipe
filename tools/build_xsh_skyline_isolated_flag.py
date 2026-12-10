#!/usr/bin/env python
"""*build the `isolated` flag of the X-Shooter sky-line table that soxspipe ships as `xsh/skylines.fits`*

This is a developer tool for DY-2725. It is not part of a reduction and not in the soxspipe command line. It changes
only the values of the `isolated` column and adds header cards that record the rule. The lines, their fluxes, the row
order and the column names and formats stay as they are.

**Usage**

Run it from the worktree with the `soxspipe` environment interpreter. Give the date of the build, so that a rerun with
the same arguments gives the same file.

```bash
PYTHONPATH=. ~/anaconda/envs/soxspipe/bin/python tools/build_xsh_skyline_isolated_flag.py --date 2026-12-10
```

The run prints the number of isolated lines in each arm.

**The rule**

The flag uses the blend-merge rule of `soxspipe.commonutils.toolkit.merge_blended_skylines` (DY-1645), through
`flag_isolated_skylines`. Lines brighter than 0.5 are chained into one blend while each gap is below the merge gap. A
blend is isolated when its summed flux is above 5 and no other blend with more than 0.2 times its flux lies within the
isolation radius. Every row of an isolated blend is flagged.

The SOXS values of the merge gap (0.1 nm) and the isolation radius (0.35 nm) are widths in wavelength, so they scale
with the width of a resolution element, lambda / R. For each arm, both widths are multiplied by R_SOXS / R_XSH:
X-Shooter VIS resolves about twice as finely as SOXS VIS, so its widths are about half; X-Shooter NIR resolves a little
less finely than SOXS NIR, so its widths are a little larger (ruling of 2026-12-10 on DY-2725).

- R_SOXS is the measured `SLIT1.0` resolving power of `soxs_detector_parameters.yaml` (DY-2378): VIS 4770, NIR 6147.
- R_XSH is the nominal X-Shooter resolving power for the 0.9 arcsec slit, from the ESO X-Shooter User Manual: VIS 8900,
  NIR 5600. The repository has no measured X-Shooter value.

Each arm covers the wavelength range of its shipped X-Shooter spectral format table, from the smallest `WLMIN` to the
largest `WLMAX` of its orders. A line inside only one arm takes that arm's flag. A line in the range both arms cover is
flagged only when the rule flags it at both arms' widths, because both arms read the one flag. A line outside both arms
is not flagged.

The SOXS flags were set by hand and are not built by this rule. They are not changed.
"""

from __future__ import annotations

import argparse
import datetime
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from soxspipe.commonutils.toolkit import (
    SKYLINE_ISOLATION_NM,
    SKYLINE_MERGE_GAP_NM,
    SKYLINE_MIN_GROUP_FLUX,
    SKYLINE_MIN_LINE_FLUX,
    SKYLINE_NEIGHBOUR_FLUX_RATIO,
    flag_isolated_skylines,
)

STATIC_DIR = Path(__file__).resolve().parents[1] / "soxspipe" / "resources" / "static_calibrations"
DEFAULT_TABLE = STATIC_DIR / "xsh" / "skylines.fits"
SCRIPT_PATH = "tools/build_xsh_skyline_isolated_flag.py"
ARMS = ("VIS", "NIR")
FLAG_COLUMN = "isolated"

# MEASURED SOXS SLIT1.0 RESOLVING POWER (soxs_detector_parameters.yaml, DY-2378)
R_SOXS = {"VIS": 4770, "NIR": 6147}
R_SOXS_SOURCE = "soxs_detector_parameters.yaml spec-res SLIT1.0"
# NOMINAL X-SHOOTER RESOLVING POWER FOR THE 0.9 ARCSEC SLIT (ESO X-SHOOTER USER MANUAL)
R_XSH = {"VIS": 8900, "NIR": 5600}
R_XSH_SOURCE = "ESO X-shooter User Manual, 0.9 arcsec slit"


def scaled_widths(arm: str) -> tuple[float, float]:
    """*the merge gap and the isolation radius (nm) of an X-Shooter arm, scaled from the SOXS values by R_SOXS / R_XSH*

    **Key Arguments:**

    - ``arm`` -- ``VIS`` or ``NIR``

    **Return:**

    - ``widths`` -- the merge gap and the isolation radius, in nm
    """
    scale = R_SOXS[arm] / R_XSH[arm]
    return SKYLINE_MERGE_GAP_NM * scale, SKYLINE_ISOLATION_NM * scale


def arm_ranges(xshStaticDir: Path) -> dict[str, tuple[float, float]]:
    """*the wavelength range (nm) of each X-Shooter arm: the smallest WLMIN and the largest WLMAX of its orders*

    **Key Arguments:**

    - ``xshStaticDir`` -- the folder that holds `SPECTRAL_FORMAT_TAB_<ARM>.fits`

    **Return:**

    - ``ranges`` -- the first and last wavelength of each arm in ``ARMS``
    """
    ranges = {}
    for arm in ARMS:
        with fits.open(Path(xshStaticDir) / f"SPECTRAL_FORMAT_TAB_{arm}.fits") as hdul:
            data = hdul[1].data
            ranges[arm] = (float(np.min(data["WLMIN"])), float(np.max(data["WLMAX"])))
    return ranges


def _arm_masks(wavelengths: np.ndarray, armRanges: dict[str, tuple[float, float]]) -> dict[str, np.ndarray]:
    return {arm: (wavelengths >= first) & (wavelengths <= last) for arm, (first, last) in armRanges.items()}


def build_isolated_flags(skylinesDF: pd.DataFrame, armRanges: dict[str, tuple[float, float]]) -> np.ndarray:
    """*flag each sky line that is isolated in every X-Shooter arm that covers it*

    **Key Arguments:**

    - ``skylinesDF`` -- the sky-line table, with ``WAVELENGTH`` and ``FLUX`` columns, in any row order
    - ``armRanges`` -- the wavelength range of each arm, from ``arm_ranges``

    **Return:**

    - ``isIsolated`` -- a boolean numpy array, one value per row
    """
    wavelengths = pd.to_numeric(skylinesDF["WAVELENGTH"], errors="coerce").to_numpy(dtype=float)
    isCovered = np.zeros(len(skylinesDF), dtype=bool)
    isRejected = np.zeros(len(skylinesDF), dtype=bool)
    for arm, inArm in _arm_masks(wavelengths, armRanges).items():
        mergeNm, isolationNm = scaled_widths(arm)
        # THE RULE RUNS OVER THE WHOLE TABLE, SO A LINE NEAR AN ARM EDGE STILL SEES ITS NEIGHBOURS
        armFlags = flag_isolated_skylines(skylinesDF, mergeNm=mergeNm, isolationNm=isolationNm)
        isCovered |= inArm
        isRejected |= inArm & ~armFlags
    return isCovered & ~isRejected


def _replace_card(header: fits.Header, keyword: str, value: str) -> None:
    """*replace a card in place, also when astropy read it as a record-valued card such as ``TCOMM3.Expression``*

    **Key Arguments:**

    - ``header`` -- the header to change
    - ``keyword`` -- the keyword to replace, or to add when the header has no such card
    - ``value`` -- the new value
    """
    positions = [
        index
        for index, card in enumerate(header.cards)
        if card.keyword == keyword or card.keyword.startswith(f"{keyword}.")
    ]
    if not positions:
        header[keyword] = value
        return
    for index in reversed(positions):
        del header[index]
    header.insert(positions[0], (keyword, value))


def _record_rule(header: fits.Header, date: str, counts: dict[str, int]) -> None:
    header["ISOMETH"] = ("merge_blended_skylines rule, scaled by R", "isolated flag rule (DY-2725)")
    header["ISODATE"] = (date, "date the isolated flag was built")
    header["ISOSCRPT"] = (SCRIPT_PATH, "script that builds the isolated flag")
    header["RSOXVIS"] = (R_SOXS["VIS"], "SOXS VIS R the rule widths refer to")
    header["RSOXNIR"] = (R_SOXS["NIR"], "SOXS NIR R the rule widths refer to")
    header["RSOXSRC"] = (R_SOXS_SOURCE, "source of RSOXVIS and RSOXNIR")
    header["RXSHVIS"] = (R_XSH["VIS"], "X-Shooter VIS R used to scale the widths")
    header["RXSHNIR"] = (R_XSH["NIR"], "X-Shooter NIR R used to scale the widths")
    header["RXSHSRC"] = (R_XSH_SOURCE, "source of RXSHVIS and RXSHNIR")
    for arm, prefix in (("VIS", "V"), ("NIR", "N")):
        mergeNm, isolationNm = scaled_widths(arm)
        header[f"{prefix}MERGENM"] = (round(mergeNm, 6), f"{arm} blend merge gap [nm]")
        header[f"{prefix}ISOLNM"] = (round(isolationNm, 6), f"{arm} isolation radius [nm]")
    header["NBRRATIO"] = (SKYLINE_NEIGHBOUR_FLUX_RATIO, "neighbour flux ratio that rejects a blend")
    header["MINLFLUX"] = (SKYLINE_MIN_LINE_FLUX, "faintest line that takes part")
    header["MINGFLUX"] = (SKYLINE_MIN_GROUP_FLUX, "faintest blend that can be isolated")
    header["NISOVIS"] = (counts["VIS"], "isolated lines in the VIS range")
    header["NISONIR"] = (counts["NIR"], "isolated lines in the NIR range")


def write_table(inPath: Path, outPath: Path, xshStaticDir: Path, date: str) -> dict[str, int]:
    """*rebuild the isolated flag of a sky-line table and write the table, with header cards that record the rule*

    **Key Arguments:**

    - ``inPath`` -- the sky-line table to read
    - ``outPath`` -- the file to write. It may be ``inPath``
    - ``xshStaticDir`` -- the folder that holds the X-Shooter spectral format tables
    - ``date`` -- the build date to record, as YYYY-MM-DD

    **Return:**

    - ``counts`` -- the number of isolated lines in the range of each arm
    """
    with fits.open(inPath, memmap=False) as hdul:
        table = hdul[1]
        skylinesDF = pd.DataFrame(
            {
                "WAVELENGTH": np.asarray(table.data["WAVELENGTH"], dtype=float),
                "FLUX": np.asarray(table.data["FLUX"], dtype=float),
            }
        )
        armRanges = arm_ranges(xshStaticDir)
        isIsolated = build_isolated_flags(skylinesDF, armRanges)
        # ASSIGN INTO THE EXISTING COLUMN, SO ITS FORMAT AND THE HEADER LAYOUT STAY AS THEY ARE
        table.data[FLAG_COLUMN][:] = isIsolated

        masks = _arm_masks(skylinesDF["WAVELENGTH"].to_numpy(), armRanges)
        counts = {arm: int(isIsolated[mask].sum()) for arm, mask in masks.items()}
        columnIndex = table.columns.names.index(FLAG_COLUMN) + 1
        _replace_card(table.header, f"TCOMM{columnIndex}", "1 = isolated sky line; rule in ISOMETH")
        _record_rule(table.header, date, counts)
        # WRITE THROUGH MEMORY, SO THE TABLE CAN BE WRITTEN OVER ITSELF
        buffer = io.BytesIO()
        hdul.writeto(buffer)
    Path(outPath).write_bytes(buffer.getvalue())
    return counts


def main(argv: list[str] | None = None) -> int:
    """*parse the command line, rebuild the flag and print the count per arm*

    **Key Arguments:**

    - ``argv`` -- the command-line arguments. Default *None*, which reads ``sys.argv``

    **Return:**

    - ``exitCode`` -- 0
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0].strip("*"))
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE, help="the sky-line table to rebuild in place")
    parser.add_argument("--date", default=datetime.date.today().isoformat(), help="the build date to record")
    arguments = parser.parse_args(argv)
    counts = write_table(arguments.table, arguments.table, STATIC_DIR / "xsh", arguments.date)
    for arm, count in counts.items():
        print(f"{arm}: {count} isolated lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
