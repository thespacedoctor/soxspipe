"""Acceptance checks for the real VIS and NIR stare reductions.

The stare recipe is the only recipe that models the sky with the b-spline fit in
`subtract_sky`, so these checks are the end-to-end guard on that fit. As with the offset
check, the reduction is not bit-reproducible across hardware, so each value is asserted
within a band. The sky bands are narrow enough that a sky model of zero, or one doubled,
fails them. The centres were re-recorded on 2026-10-14 from six bit-identical CI
runs (38566513736, 38566517851, 38566520911, 38566524861,
38566528464 and 38566531516), after the DY-1279 object-wing correction and the
DY-1518 background mask (DY-1521). DY-1279 removed object light from the VIS sky
model of this bright standard, so its sky levels fell by about 85%. A local arm64
reduction lands up to 5% away, so expect local runs to sit near the band edges. The
NIR detected fraction and blue end swing with small upstream changes (DY-994).

Re-recorded again on 2026-10-16 from two bit-identical CI runs (38915352201 and
38915356992) in the DY-1612 pull request. These moves predate DY-1612: a gate run on
develop itself (38918109330, bc80f1d1) gave the same values. They arrived through
merges into develop, where the gate does not run. The VIS blue end moved from 348.02
to 348.14 nm and its sky counts median fell 7%; the NIR blue end moved from 794.58 to
795.06 nm and its SNR median fell from 16.91 to 14.09.

The two `fluxcalMedian` values were re-recorded on 2026-10-18 from six bit-identical
CI runs (39165616944, 39165618635, 39165620359, 39165622153, 39165623841 and
39165625784), after the response curve became a log-space spline (DY-1614). The VIS
median rose 2.9% and the NIR median fell 3.2%.

The NIR `fluxcalMedian` was re-recorded on 2026-10-19 from six bit-identical CI runs
(39290451388, 39290461991, 39290472137, 39290482158, 39290492461 and 39290503644),
after the NIR response fit change (DY-1647). It rose 0.6%. The VIS values moved by
0.01% or less, inside their bands, and were left as they are (DY-1648).

The extinction correction became linear instead of a staircase on 2026-10-21 (DY-1684).
In gate run 39616315251 the VIS `fluxcalMedian` fell 0.41%, inside its band, and was left
as it is. NIR does not use the extinction correction.

Both `fluxcalMedian` values were re-recorded on 2026-10-21 from six bit-identical CI
runs (39680454564, 39680459968, 39680464192, 39680468399, 39680472907 and 39680476407),
after DY-1674, DY-1675, DY-1679, DY-1680 and DY-1684 changed the standard-star
responses. The VIS median fell 0.42% (DY-1684) and the NIR median rose 0.12% (DY-1690,
DY-1691).

The three VIS sky levels were re-recorded on 2026-10-25 from two bit-identical CI runs
(40228813366 and 40230557587), after the object-wing correction stopped over-correcting
(DY-1964). Its old zero point, the faintest 1 arcsec of the profile, took far more
object light out of this frame's sky model than it held: the far slit sat 1 to 3 sigma
above zero. The sky counts median rose from 6.35 to 23.88, the sky model median from
9.06 to 43.20 and the p90 from 93.79 to 274.43. A local run with the correction off
gives 37.16 sky counts, so most of the 85% fall recorded for DY-1279 was over-correction.
The VIS fluxcal median fell 0.72% and the SNR median 0.7%, inside their bands, and were
left as they are. The NIR values moved inside their bands.

Both stare baselines were re-recorded on 2026-10-27 from six bit-identical CI runs
(40509952494, 40509961437, 40509971714, 40509980343, 40509989297 and 40509997772) of
develop 9869275e (DY-1980, DY-1646). The VIS values are bit-identical to DY-1964 gate
run 40232449617: DY-1958, DY-1972, DY-1973 and DY-1975 do not move them, and the
re-record only takes in the DY-1964 SNR (-0.69%) and fluxcal (-0.72%) drops left inside
their bands then. DY-1645 had already been absorbed by the 2026-10-21 re-record. The NIR
fluxcal median fell 6.03%, 5.4% of it from DY-1964. The NIR sky counts median rose 3.4%,
the sky model median 3.1% and the p90 1.4% (DY-1964, then DY-1972 to DY-1973), and the
DY-1968 global sky-line tuning moved the blue end from 795.06 to 794.94 nm and the red
end from 2032.02 to 2031.78 nm.

Until 2026-10-27 the fluxcal assertions checked nothing. `pytest.approx` given only `rel`
keeps its default absolute tolerance of 1e-12, which passes any flux near 1e-15, so the
6.03% NIR fall above went unseen. They now pass `abs=0`.

The NIR row count, red end and fluxcal median were re-recorded on 2026-11-06 from six
bit-identical CI runs (42199793267, 42199797269, 42199800679, 42199804834, 42199808749 and
42199812239) of develop a16739c0, after the rebuilt NIR O10 and O11 multi-pinhole lines
and the higher NIR x fit degrees (DY-1989). The red end moved from 2031.78 to 2030.88 nm,
0.9 nm of its 1.0 nm band, the row count fell from 20615 to 20600 and the fluxcal median
fell 0.21%. The other NIR values and the VIS values moved inside their bands and were left
as they are. The VIS values did not move across DY-1989: their drift from these centres
arrived in earlier merges into develop, and gate run 42185090124 of 94478855 shows it.

The VIS sky model p90 and the NIR SNR median were re-recorded on 2026-11-20 from six
bit-identical CI runs (44753125473, 44753130854, 44753135752, 44753140806, 44753145774 and 44753149843) of
the DY-2322 branch at 3695bd00. One gate run per merge into develop since v0.19.1 named each
cause (DY-2325). Against the old centres, the VIS p90 rose from 274.43 to 307.61 when the wing model stopped
overshooting (DY-2079). The NIR SNR median rose from 13.95 to 23.94: this frame has NDIT 4,
and in gate runs the NDIT error model took it from 14.09 to 24.06 (DY-2317). It rises by
less than the square root of 4, as the SNR of the NDIT 2 ATLAS26lxa frames rose by less
than the square root of 2 in DY-2317, where the sky-error inflation (DY-1973) grew as the
errors shrank. The
read noise from the median dark pair moved it by -0.5% (DY-2322). The other values moved
inside their bands, the largest being the NIR fluxcal median at +3.1% and the VIS sky model
median at -3.7%, and were left as they are.

The NIR SNR median was re-recorded on 2026-11-20 from six bit-identical CI runs (44837121586, 44837124961,
44837128846, 44837131758, 44837134615 and 44837138301) of the DY-2341 branch at
e5776edb. The SNR median fell from 23.94 to 23.70 (-1.0%). The frame has 20 up-the-ramp samples, so its read noise is
now 11.01 e- from the NDSAMPLES table, not the master dark's `QC RAW RON`, and the stare sky fit adds the master dark's
own table noise. Develop run 44829384479 gave 23.94, so the move is DY-2341's. The other NIR values moved by 0.4% or
less, and the VIS values did not move. They were left as they are.

The 5 NIR values below were re-recorded on 2026-11-30 for the order 11 and 12 Hg I 1692.090 nm wavelength and the
removed order 11 Ne I 1716.194 nm set in both NIR pinhole line tables (DY-2484). All of them use one method: new
centre = old centre x (branch value / develop value), the two values from one local run of develop 52288ba0 and one of
the branch on the CI raw data (two runs of each side agreed on every value). The ratio takes out the offset between a
Mac and CI and leaves each earlier drift of develop in place, so a value that already failed on develop still fails. A
value the change did not move was left as it is. The centres are provisional: six CI runs of the branch must confirm
them. The old centre, the ratio and the new centre of each:

- snr median: 23.70 x 1.003207 = 23.78
- fluxcal median: 2.816848748728904e-15 x 1.005010 = 2.83096e-15
- sky counts median: 18.00847053527832 x 0.991275 = 17.8513
- sky model median: 20.919416427612305 x 1.006897 = 21.0637
- sky model p90: 91.07568664550783 x 1.054062 = 95.9994

The NIR row count, the SNR median and the fluxcal median already fail on develop (DY-2348, DY-2350) and still fail
here; they stay with DY-2376. The VIS stare was not run: a NIR line table cannot move it.

On 2026-12-03 the two baselines moved to the two arms of one template run (DY-2375): the CD-32 5613 stare of
2026-01-24 (OBS ID 1000609316, TPL START 2026-01-24T08:07:48, slit 5.0 arcsec in both arms). The gate joins them, so
they must share their `(OBS ID, TPL START)` set. Every value above is the old Feige110 VIS and CD-32 5613 NIR
history, which no longer applies to a gate SOF. The new centres are single local arm64 reductions on the staged
dataset (none of the 1433 QC rows of the whole chain failed), so they are provisional: they carry the offset between a
Mac and CI that the earlier re-records measured at up to 5%. DY-2376 re-records them from six CI runs. The wave step
is the median of the log-lambda grid (DY-2326), where the old centres held the 0.02 nm and 0.06 nm grids. The
spectrum table now also holds `BGFLUX` and `QUAL`, and the product folder also holds the `_2D` and `_2D_NOSKYSUB`
files (DY-2367).

Six bit-identical CI runs of develop d3d39027 (47777729058, 47777732985, 47777737047, 47777742765, 47777747025 and
47777751337, 2026-12-07) confirm the NIR centres: the row count, the SNR median, the sky levels and the wave ends agree
to 0.01% or better, and the fluxcal median reads 5.78908e-15 against 5.78305e-15 (+0.10%). They were left as they are.
The VIS stare did not report in those runs: its recipe logs an error note, `The object spills over the slit edge in
order(s) 1 (r, 538.1-674.9 nm, 21% of slices)`, so the product folder also holds `_SPECTRUM_ERROR.log` and the product
assertion failed before the reduction was measured (DY-2651). The test now reports every value before it asserts the
product set, so the next run records the VIS values. The VIS centres above are still the local ones, awaiting the
DY-2651 fix.

Since 2026-12-09 the test also reads the rectified 2D spectrum, `<stem>_2D.fits`, and checks that the object sits at
the same slit position on both sides of each order join, to 0.5 arcsec (DY-2654). This guards the DY-2647 per-order
slit-illumination shift on real data. `tests/real_data/join_trace.py` holds the rule. A join is skipped when a window
reaches into the 1340-1450 nm or 1800-1950 nm telluric band, or when its peak contrast is below 20. Single local arm64
reductions of develop 949b1832 on the staged dataset give these offsets (arcsec):

- VIS (`SLIT ILLUM APPLIED 0`, so DY-2647 does not move it): 2-3 at 432 nm +0.03, 3-1 at 540 nm +0.36, 1-4 at 673 nm
  -0.05, contrast 249 to 293.
- NIR (`SLIT ILLUM APPLIED 1`): the 11 checked joins read -0.25 to +0.04, contrast 103 to 351. Joins 15-14 at 1342 nm
  (-5.81, contrast 191), 14-13 at 1442 nm (+0.09, contrast 70) and 11-10 at 1853 nm (+7.95, contrast 1.5) are
  telluric and only reported.

The VIS joins are report-only until DY-2711 is fixed. The gate archive holds no VIS calibrations from January 2026, so
CI reduces the VIS frame with a spatial solution 146 days older than the science frame. With it, CI run 48319473689
read -1.363, -1.795 and +0.498 arcsec at the three VIS joins (SLIT DRIFT -1.56 arcsec), and a local reduction with
September 2025 calibrations reproduced them to 0.04 arcsec. No VIS order of this SLIT5.0 frame has a slit-illumination
offset, so DY-2647 cannot correct them. The NIR joins stay asserted, and CI read all 11 within 0.25 arcsec.

Since DY-2711 the VIS joins are asserted too. An order with no slit-illumination offset now takes an offset measured
from the object trace, lined up with its neighbours where the orders overlap. Local arm64 reductions with the September
2025 calibrations (the CI case) read +0.100, -0.004 and -0.037 arcsec at the three VIS joins (contrast 170 to 286),
against -1.378, -1.759 and +0.496 on develop e5b37331. On the NIR frame six orders (14 and 20 to 24) also take trace
offsets, each lined up with its nearest order that has a slit-illumination offset; the 11 checked NIR joins read -0.25
to +0.03 arcsec, as before. Only the `_2D` and `_2D_NOSKYSUB` files change. These are local values: CI must confirm
them.
"""

from __future__ import annotations

import sqlite3
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from tests.real_data.join_trace import CHECKED, JoinTrace, join_problems, read_join_traces
from tests.real_data.phase3_products import STARE_NIR_SOF, STARE_VIS_SOF
from tests.real_data.reporting import report

pytestmark = pytest.mark.real_data

# A SKY OR FLUX LEVEL MAY DRIFT BY THIS FRACTION ACROSS RUNNER HARDWARE. A BROKEN SKY
# MODEL (ZERO, OR DOUBLED) MOVES THESE LEVELS BY 100%, SO IT CANNOT HIDE INSIDE THE BAND
LEVEL_REL = 0.05
# SAMPLES DET FRAC IS A FRACTION OF ~600 (VIS) OR ~3700 (NIR) TRACE SAMPLES
DETECTED_FRACTION_ABS = 0.02
# THE STEP OF THE LOG-LAMBDA GRID GROWS WITH WAVELENGTH, SO ITS MEDIAN FOLLOWS THE ENDS OF THE SPECTRUM.
# 1E-4 NM IS 0.3% OF IT
WAVE_STEP_ABS = 1e-4
# THE OBJECT MUST SIT AT THE SAME SLIT POSITION, TO THIS MANY ARCSEC, ON BOTH SIDES OF EVERY CHECKED ORDER JOIN OF
# THE RECTIFIED 2D SPECTRUM (DY-2647, DY-2654). `tests/real_data/join_trace.py` HOLDS THE RULE FOR WHICH JOINS COUNT
JOIN_OFFSET_ABS = 0.5


@dataclass(frozen=True)
class StareBaseline:
    """The approved values for one stare reduction."""

    stem: str
    obsDate: str
    nOrders: int
    rows: int
    rowsAbs: int
    waveMin: float
    waveMinAbs: float
    waveMax: float
    waveStep: float
    snrMedian: float
    fluxcalMedian: float
    skyCountsMedian: float
    skyModelMedian: float
    skyModelP90: float
    detectedFraction: float
    # THE VIS OBJECT-TRACE PRODUCT IS NAMED FROM THE UPPER-CASED OBJECT NAME
    objtraceStem: str
    # THE ORDER JOINS OF THE 2D SPECTRUM THAT ARE OUTSIDE THE TELLURIC BANDS AND CLEAR THE CONTRAST FLOOR
    joinsChecked: int
    # FALSE MAKES THE 2D JOIN CHECK OF THIS ARM REPORT-ONLY: ITS JOINS ARE REPORTED BUT NOT ASSERTED
    isJoinAsserted: bool


_VIS_STEM = STARE_VIS_SOF.removesuffix(".sof")
_NIR_STEM = STARE_NIR_SOF.removesuffix(".sof")

BASELINES = [
    pytest.param(
        StareBaseline(
            stem=_VIS_STEM,
            obsDate="2026-01-24T08:08:11.480",
            nOrders=4,
            # LOG-LAMBDA STEPS OF ABOUT 0.032 NM, SO ±50 ROWS IS ±1.6 NM OF SPECTRAL COVERAGE
            rows=15_013,
            rowsAbs=50,
            waveMin=347.99,
            waveMinAbs=0.04,
            waveMax=849.80,
            waveStep=0.032342,
            snrMedian=182.12,
            fluxcalMedian=1.06113e-13,
            skyCountsMedian=35.1840,
            skyModelMedian=36.2115,
            # DY-2661: PIXELS OUTSIDE AN ORDER'S WLMIN-WLMAX ARE LEFT OUT OF THE SKY MODEL, SO THE P90 ROSE FROM 136.610
            skyModelP90=147.471,
            # DY-2661: SAMPLES OUTSIDE WLMIN-WLMAX HIT BLANKED PIXELS, SO THE FRACTION FELL FROM 0.931
            detectedFraction=0.894,
            objtraceStem=_VIS_STEM,
            # ALL 3 JOINS. NO VIS ORDER HAS A SLIT-ILLUMINATION OFFSET, SO THE OBJECT TRACE PLACES THEM (DY-2711)
            joinsChecked=3,
            isJoinAsserted=True,
        ),
        id="vis",
    ),
    pytest.param(
        StareBaseline(
            stem=_NIR_STEM,
            obsDate="2026-01-24T08:08:09.5705",
            nOrders=15,
            # LOG-LAMBDA STEPS OF ABOUT 0.056 NM, SO ±25 ROWS IS ±1.4 NM OF SPECTRAL COVERAGE
            rows=21_369,
            rowsAbs=25,
            waveMin=795.13,
            waveMinAbs=0.12,
            waveMax=2031.43,
            waveStep=0.055790,
            snrMedian=75.643,
            fluxcalMedian=5.78305e-15,
            skyCountsMedian=80.4761,
            skyModelMedian=101.127,
            skyModelP90=372.745,
            detectedFraction=0.972,
            objtraceStem=_NIR_STEM,
            # 11 OF 14 JOINS: 15-14 (1342 NM), 14-13 (1442 NM) AND 11-10 (1853 NM) HAVE A WINDOW IN A TELLURIC BAND
            joinsChecked=11,
            isJoinAsserted=True,
        ),
        id="nir",
    ),
]


def _stare_product_directory(workspace_path: Path, stem: str) -> Path:
    product_paths = list(workspace_path.rglob(f"{stem}_SPECTRUM.fits"))
    assert len(product_paths) == 1, f"expected one merged product for {stem}, found {product_paths}"
    return product_paths[0].parent


def _sky_model_levels(sky_model_path: Path) -> tuple[float, float]:
    """Return the median and 90th percentile of the sky model over good in-order pixels."""
    with fits.open(sky_model_path) as sky_hdus:
        sky = np.asarray(sky_hdus["FLUX"].data, dtype=float)
        quality = np.asarray(sky_hdus["QUAL"].data)
    # THE MODEL IS ZERO BETWEEN THE ORDERS, SO ZEROS WOULD SWAMP THE STATISTICS
    in_order = (quality == 0) & np.isfinite(sky) & (sky != 0)
    assert in_order.any(), f"the sky model in {sky_model_path.name} is empty or zero everywhere"
    return float(np.median(sky[in_order])), float(np.percentile(sky[in_order], 90))


def _measure_stare_reduction(
    reduced_workspace: Path, product_directory: Path, baseline: StareBaseline
) -> tuple[dict[str, float], list[JoinTrace]]:
    """Read every baselined value of one stare reduction, checking product structure on the way.

    Also returns the slit position of the object on each side of every order join of the rectified 2D spectrum.
    """
    stem = baseline.stem
    # ONE FILE HOLDS THE MERGED COUNTS AND THE FLUX-CALIBRATED COLUMNS, THE SKY AMONG THEM (DY-1361, DY-2346)
    with fits.open(product_directory / f"{stem}_SPECTRUM.fits") as spectrum_hdus:
        assert len(spectrum_hdus) == 2
        assert spectrum_hdus[0].header["INSTRUME"] == "SOXS"
        assert spectrum_hdus[0].header["ESO PRO REC1 ID"] == "soxs-stare"
        assert spectrum_hdus[0].header["DATE-OBS"] == baseline.obsDate
        assert spectrum_hdus[0].header["ESO PRO CATG"] in {"SCI_SLIT_FLUX_VIS", "SCI_SLIT_FLUX_NIR"}
        spectrum_table = spectrum_hdus[1].data
        assert spectrum_table.names == [
            "WAVE",
            "FLUX",
            "ERR",
            "BGFLUX",
            "FLUX_COUNTS",
            "ERR_COUNTS",
            "SKY_COUNTS",
            "SNR",
            "QUAL",
            "FLUX_BOXCAR",
            "FLUX_BOXCAR_COUNTS",
            "BGFLUX_COUNTS",
        ]
        merged_wave = np.asarray(spectrum_table["WAVE"], dtype=float)
        measured = {
            "merged rows": len(spectrum_table),
            "snr median": float(np.nanmedian(spectrum_table["SNR"])),
            "sky counts median": float(np.nanmedian(spectrum_table["SKY_COUNTS"])),
            "fluxcal rows": len(spectrum_table),
            "fluxcal median": float(np.nanmedian(spectrum_table["FLUX"])),
        }
    measured["wave min"] = float(np.nanmin(merged_wave))
    measured["wave max"] = float(np.nanmax(merged_wave))
    measured["wave step median"] = float(np.nanmedian(np.diff(merged_wave)))

    measured["sky model median"], measured["sky model p90"] = _sky_model_levels(
        product_directory / f"{stem}_SKYMODEL.fits"
    )

    with sqlite3.connect(reduced_workspace / "soxspipe.db") as connection:
        qc_rows = connection.execute(
            "SELECT qc_name, qc_value FROM quality_control "
            "WHERE soxspipe_recipe = ? AND sof_name = ? "
            "AND qc_name IN (?, ?)",
            ("soxs-stare", f"{stem}.sof", "N ORDERS", "SAMPLES DET FRAC"),
        ).fetchall()
    # ONE ROW PER QC NAME: A DUPLICATE OR A MISSING ROW FAILS HERE RATHER THAN BEING SILENTLY COLLAPSED
    assert sorted(name for name, _ in qc_rows) == ["N ORDERS", "SAMPLES DET FRAC"]
    qc_values = dict(qc_rows)
    measured["n orders"] = float(qc_values["N ORDERS"])
    measured["samples det frac"] = float(qc_values["SAMPLES DET FRAC"])

    joins = read_join_traces(product_directory / f"{stem}_2D.fits", product_directory / f"{stem}_EXTRACTED_ORDERS.fits")
    measured["joins checked"] = sum(join.status == CHECKED for join in joins)
    return measured, joins


def _report_join(join: JoinTrace) -> None:
    report(
        f"join {join.label}",
        f"offset {join.offset:+.3f} arcsec (blue {join.bluePeak:+.3f}, red {join.redPeak:+.3f}), "
        f"contrast {join.contrast:.1f}, {join.status}",
    )


@pytest.mark.parametrize("baseline", BASELINES)
def test_stare_reduction_matches_approved_baseline(reduced_workspace: Path, baseline: StareBaseline) -> None:
    stem = baseline.stem
    product_directory = _stare_product_directory(reduced_workspace, stem)
    measured, joins = _measure_stare_reduction(reduced_workspace, product_directory, baseline)
    # EVERY VALUE IS REPORTED BEFORE THE FIRST ASSERTION ON THE PRODUCTS OR THE BANDS, SO A FAILING RUN STILL
    # RECORDS ALL OF THEM FOR THE NEXT RE-RECORD. EVERY JOIN IS REPORTED, SKIPPED AND LOW-CONTRAST ONES INCLUDED
    for label, value in measured.items():
        report(label, value)
    for join in joins:
        _report_join(join)

    expected_products = {
        f"{stem}_SPECTRUM.fits",
        f"{stem}_SPECTRUM.log",
        f"{stem}_SPECTRUM.txt",
        f"{stem}_EXTRACTED_ORDERS.fits",
        f"{stem}_SKYMODEL.fits",
        f"{stem}_SKYSUB.fits",
        f"{stem}_SKYSUB_RESIDUALS.fits",
        f"{stem}_2D.fits",
        f"{stem}_2D_NOSKYSUB.fits",
        f"{baseline.objtraceStem}_OBJTRACE.fits",
    }
    # THE TWO ARMS OF ONE TEMPLATE RUN SHARE A NIGHT, SO THEY SHARE A PRODUCT FOLDER: ONLY THIS ARM'S FILES COUNT
    found_products = {
        path.name for path in product_directory.iterdir() if path.name.startswith((stem, baseline.objtraceStem))
    }
    assert found_products == expected_products, f"unexpected or missing products: {found_products ^ expected_products}"

    assert measured["merged rows"] == pytest.approx(baseline.rows, abs=baseline.rowsAbs)
    # THE BLUE END IS PINNED BY THE ORDER LAYOUT, SO IT IS HELD TO TWO GRID STEPS
    assert measured["wave min"] == pytest.approx(baseline.waveMin, abs=baseline.waveMinAbs)
    assert measured["wave max"] == pytest.approx(baseline.waveMax, abs=1.0)
    assert measured["wave step median"] == pytest.approx(baseline.waveStep, abs=WAVE_STEP_ABS)
    assert measured["snr median"] == pytest.approx(baseline.snrMedian, rel=LEVEL_REL)
    assert measured["sky counts median"] == pytest.approx(baseline.skyCountsMedian, rel=LEVEL_REL)
    assert measured["fluxcal rows"] == measured["merged rows"]
    # abs=0: WITH rel ALONE pytest.approx KEEPS AN ABSOLUTE TOLERANCE OF 1e-12, WHICH PASSES ANY FLUX NEAR 1e-15
    assert measured["fluxcal median"] == pytest.approx(baseline.fluxcalMedian, rel=LEVEL_REL, abs=0)
    assert measured["sky model median"] == pytest.approx(baseline.skyModelMedian, rel=LEVEL_REL)
    assert measured["sky model p90"] == pytest.approx(baseline.skyModelP90, rel=LEVEL_REL)
    # EVERY ORDER MUST BE PRESENT: A MISSING ORDER IS A FAILURE, NOT DRIFT
    assert measured["n orders"] == baseline.nOrders
    assert measured["samples det frac"] == pytest.approx(baseline.detectedFraction, abs=DETECTED_FRACTION_ABS)
    # A JOIN THAT DROPS BELOW THE CONTRAST FLOOR MEANS THE 2D LOST THE OBJECT THERE, SO THE COUNT IS EXACT
    problems = join_problems(joins, baseline.joinsChecked, JOIN_OFFSET_ABS, baseline.isJoinAsserted)
    assert not problems, "\n".join(problems)
