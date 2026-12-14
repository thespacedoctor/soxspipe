"""Acceptance checks for the representative real NIR offset reduction.

The reduction is not bit-reproducible across hardware, so each value is asserted
within a band rather than exactly. The bands absorb the variation seen across CI
runner architectures and stay narrow enough that a real regression in extraction,
wavelength calibration or flux calibration still trips them. The centres were
re-recorded on 2026-10-16 from two bit-identical CI runs (38915352201 and
38915356992), after DY-1612 made the set (two ON positions) align its ON frames
along the slit and stack them: one ONOFF and one OBJTRACE product instead of one
per cycle, and the SNR median rose from 104.0 to 149.8. The flux-calibrated median
was re-recorded on 2026-10-18 from six bit-identical CI runs (39165616944,
39165618635, 39165620359, 39165622153, 39165623841 and 39165625784), after the
response curve became a log-space spline (DY-1614). It fell 3.0%. It was
re-recorded on 2026-10-19 from six bit-identical CI runs (39290451388, 39290461991,
39290472137, 39290482158, 39290492461 and 39290503644), after the NIR response fit
change (DY-1647), and rose 0.6% (DY-1648). It was re-recorded on 2026-10-21 from six
bit-identical CI runs (39680454564, 39680459968, 39680464192, 39680468399, 39680472907
and 39680476407), after the nod shift-and-add (DY-1674) and the flux-conserving slit
shift (DY-1679), and rose 0.15%. The SNR median did not move (DY-1691). The row
count, both wavelength ends and the flux-calibrated median were re-recorded on
2026-10-27 from six bit-identical CI runs (40509952494, 40509961437, 40509971714,
40509980343, 40509989297 and 40509997772) of develop 9869275e, after the DY-1968 global
NIR sky-line tuning moved the blue end from 795.06 to 795.3 nm, outside its band, and
the flux-calibrated median rose 0.16% (DY-1980). DY-1972 to DY-1975 did not move it.
The row count, the red end and the flux-calibrated median were re-recorded on 2026-11-06
from six bit-identical CI runs (42199793267, 42199797269, 42199800679, 42199804834,
42199808749 and 42199812239) of develop a16739c0, after the rebuilt NIR O10 and O11
multi-pinhole lines and the higher NIR x fit degrees (DY-1989) moved the red end from
2031.96 to 2030.76 nm, outside its band. The row count fell from 20612 to 20592 and the
flux-calibrated median rose 0.13%. The SNR median and the detected fraction moved inside
their bands and were left as they are. Since the `_SPECTRUM` rename (DY-2346) the recipe log is
`<stem>_SPECTRUM.log`, as for stare (DY-2441).

The 3 values below were re-recorded on 2026-11-30 for the order 11 and 12 Hg I 1692.090 nm wavelength and the removed
order 11 Ne I 1716.194 nm set in both NIR pinhole line tables (DY-2484). All of them use one method: new centre = old
centre x (branch value / develop value), the two values from one local run of develop 52288ba0 and one of the branch
on the CI raw data (two runs of each side agreed on every value). The ratio takes out the offset between a Mac and CI
and leaves each earlier drift of develop in place, so a value that already failed on develop still fails. A value the
change did not move was left as it is. The centres are provisional: six CI runs of the branch must confirm them. The
old centre, the ratio and the new centre of each:

- snr median: 149.8 x 1.001966 = 150.1
- fluxcal median: 8.26761842371472e-15 x 1.000616 = 8.27272e-15
- samples det frac: 0.984 x 1.001021 = 0.985

The row count, both wavelength ends and the wave step did not move. The row count, the wave step, the SNR median and
the fluxcal median already fail on develop (DY-2348, DY-2350) and still fail here; DY-2376 re-records them below.

The row count, the red end, the wave step, the SNR median and the fluxcal median were re-recorded on 2026-12-07 from six
bit-identical CI runs (47777729058, 47777732985, 47777737047, 47777742765, 47777747025 and 47777751337) of develop
d3d39027 (DY-2376). The log-lambda grid (DY-2348) moved them: the row count rose from 20592 to 21366, the red end from
2030.76 to 2031.61 nm (0.85 nm of its 1.0 nm band, moved with the row count), the median step fell from 0.06 nm to
0.055798 nm and the SNR median rose from 150.1 to 181.5 (+20.9%). The step of a log grid grows with wavelength, so its
band is 1e-4 nm, as for stare. The blue end and the detected fraction stayed inside their bands. The fluxcal median rose
from 8.27272e-15 to 1.27327e-14 (+53.9%). Gate runs of every develop merge from ebc8b486 (DY-2484) onward read 1.279e-14
to 1.273e-14, so the 8.27272e-15 centre was never a CI value; the move came with the log-lambda grid and the count
columns (DY-2348, DY-2350), as DY-2484 noted, and DY-2485 moved it a further -0.5%.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from tests.real_data.reporting import report

pytestmark = pytest.mark.real_data


_PRODUCT_STEM = "20250514T040311_NIR_3_OFFSET_OBJ_SLIT1_0_300_0S_SOXS_CD-4412736"


def _offset_product_directory(workspace_path: Path) -> Path:
    product_paths = list(workspace_path.rglob(f"{_PRODUCT_STEM}_SPECTRUM.fits"))
    assert len(product_paths) == 1
    return product_paths[0].parent


def test_nir_offset_reduction_matches_approved_baseline(reduced_workspace: Path) -> None:
    product_directory = _offset_product_directory(reduced_workspace)
    expected_products = {
        f"{_PRODUCT_STEM}_SPECTRUM.log",
        f"{_PRODUCT_STEM}_SPECTRUM.fits",
        f"{_PRODUCT_STEM}_SPECTRUM.txt",
        f"{_PRODUCT_STEM}_2D.fits",
        f"{_PRODUCT_STEM}_OBJTRACE_STACK.fits",
        f"{_PRODUCT_STEM}_ONOFF_STACK.fits",
        # THE PER-ORDER EXTRACTION TABLE OF THE STACKED FRAME (DY-2718)
        f"{_PRODUCT_STEM}_EXTRACTED_ORDERS_STACK.fits",
    }
    productNames = {path.name for path in product_directory.iterdir()}

    spectrum_path = product_directory / f"{_PRODUCT_STEM}_SPECTRUM.fits"
    # ONE FILE HOLDS THE MERGED COUNTS AND THE FLUX-CALIBRATED COLUMNS (DY-2346). AN OFFSET SPECTRUM CARRIES NO SKY
    # COLUMN: ITS "SKY" FRAME IS THE OFF FRAME, NOT A SKY MODEL (DY-1361)
    with fits.open(spectrum_path) as spectrum_hdus:
        assert len(spectrum_hdus) == 2
        assert spectrum_hdus[0].header["INSTRUME"] == "SOXS"
        assert spectrum_hdus[0].header["ESO PRO REC1 ID"] == "soxs-offset"
        assert spectrum_hdus[0].header["ESO PRO CATG"] == "SCI_SLIT_FLUX_NIR"
        dateObs = spectrum_hdus[0].header["DATE-OBS"]
        spectrum_table = spectrum_hdus[1].data
        assert spectrum_table.names == [
            "WAVE",
            "FLUX",
            "ERR",
            "FLUX_COUNTS",
            "ERR_COUNTS",
            "SNR",
            "QUAL",
            "FLUX_BOXCAR",
            "FLUX_BOXCAR_COUNTS",
        ]
        mergedRows = len(spectrum_table)
        mergedWave = np.asarray(spectrum_table["WAVE"], dtype=float)
        snrMedian = float(np.nanmedian(spectrum_table["SNR"]))
        fluxcalRows = len(spectrum_table)
        fluxcalMedian = float(np.nanmedian(spectrum_table["FLUX"]))
    waveMin = float(np.nanmin(mergedWave))
    waveMax = float(np.nanmax(mergedWave))
    waveStep = float(np.nanmedian(np.diff(mergedWave)))

    with sqlite3.connect(reduced_workspace / "soxspipe.db") as connection:
        qc_values = dict(
            connection.execute(
                "SELECT qc_name, qc_value FROM quality_control "
                "WHERE soxspipe_recipe = ? AND obs_date_utc LIKE ? "
                "AND qc_name IN (?, ?)",
                ("soxs-offset", "2025-05-14%", "N ORDERS", "SAMPLES DET FRAC"),
            )
        )
    nOrders = float(qc_values["N ORDERS"])
    detectedFraction = float(qc_values["SAMPLES DET FRAC"])

    # EVERY VALUE IS REPORTED BEFORE THE FIRST BAND ASSERTION, SO A FAILING RUN STILL
    # RECORDS ALL OF THEM FOR THE NEXT RE-RECORD
    report("merged rows", mergedRows)
    report("wave min", waveMin)
    report("wave max", waveMax)
    report("wave step median", waveStep)
    report("snr median", snrMedian)
    report("fluxcal rows", fluxcalRows)
    report("fluxcal median", fluxcalMedian)
    report("n orders", nOrders)
    report("samples det frac", detectedFraction)
    report("products", sorted(productNames))
    report("date-obs", dateObs)

    assert productNames == expected_products
    assert dateObs == "2025-05-14T04:03:11.8311"

    # THE MERGED GRID RUNS FROM THE BLUEST TO THE REDDEST EXTRACTED SAMPLE ON THE LOG-LAMBDA
    # GRID, IN STEPS OF ABOUT 0.056 NM, SO THE ROW COUNT FOLLOWS THE RED END. ±25 ROWS IS
    # ±1.4 NM OF SPECTRAL COVERAGE. 20592 UNTIL 2026-12-07 (DY-2348)
    assert mergedRows == pytest.approx(21_366, abs=25)
    # THE BLUE END IS PINNED BY THE ORDER LAYOUT, SO IT IS HELD TO TWO GRID STEPS
    assert waveMin == pytest.approx(795.3, abs=0.12)
    # 2030.76 UNTIL 2026-12-07 (DY-2348)
    assert waveMax == pytest.approx(2031.61, abs=1.0)
    # THE STEP OF THE LOG-LAMBDA GRID GROWS WITH WAVELENGTH, SO ITS MEDIAN FOLLOWS THE ENDS OF THE SPECTRUM.
    # 0.06 NM UNTIL 2026-12-07 (DY-2348)
    assert waveStep == pytest.approx(0.055798, abs=1e-4)
    # 150.1 UNTIL 2026-12-07 (DY-2348)
    assert snrMedian == pytest.approx(181.5, abs=2.0)
    assert fluxcalRows == pytest.approx(21_366, abs=25)
    assert fluxcalRows == mergedRows
    # abs=0: WITH rel ALONE pytest.approx KEEPS AN ABSOLUTE TOLERANCE OF 1e-12, WHICH PASSES ANY FLUX NEAR 1e-15
    # 8.27272e-15 UNTIL 2026-12-07 (DY-2348, DY-2350)
    assert fluxcalMedian == pytest.approx(1.27327e-14, rel=0.05, abs=0)
    # EVERY ORDER MUST BE PRESENT: A MISSING ORDER IS A FAILURE, NOT DRIFT
    assert nOrders == 15
    assert detectedFraction == pytest.approx(0.985, abs=0.02)
