"""Acceptance checks for the calibration and standard-star reductions of the real-data gate (DY-257).

The gate reduces three science SOFs, and each `reduce sof` builds the calibration chain
that SOF needs. The science baselines catch a calibration change only when it moves the
final spectrum. These checks hold every calibration SOF and both standard-star `nod`
SOFs to their own QC values, read from the workspace's `quality_control` table, and
check the response curve of each standard star. The gate reduces 23 calibration SOFs
and 2 standard-star SOFs.

Three QCs are checked only where the recipe writes them. The VIS order-centre runs write
no `Y RES SD`, and the VIS master flats write no `N LOW SENS`. The dispersion solution
writes no QC for its missing arc lines (`DISP_MAP_LINES_MISSING` is a product, the
`_MISSED_LINES.fits` table), so its detected-line count `DETLINES NUM` is held exactly
instead. `MDARK MEDIAN` sits within 2 e- of zero, so its 5% band is a few hundredths of
an electron wide; it holds only because the CI runs are bit-identical.

The check reads the response curve from the `RESPONSE` table of the response product,
the way flux calibration does. It evaluates the curve on a fixed 1 nm grid inside each
arm with the pipeline's own flux-calibration function, and bands the median and three
fixed wavelengths inside the grid. The grids stop well short of the arm edges, where
the curve is extrapolated. NIR also bands one point outside its grid, at 2020 nm in the
K band. The DY-1647 telluric masks blank that region, so no data constrain the curve
there and the value is the spline's extrapolation. The point guards it anyway, because
the DY-1674 and DY-1679 regressions moved it. Its centre was recorded on 2026-10-22 from
six bit-identical CI runs (39770082366, 39770085713, 39770089302, 39770092950,
39770096520 and 39770099985) of develop 55faf0fd plus a report-only probe (DY-1712).

Bands follow the stare convention: levels, residuals and RMS values to 5% relative,
fractions to ±0.02 absolute, and counts exactly. The centres were re-recorded on
2026-10-14 from six bit-identical CI runs (38566513736, 38566517851, 38566520911,
38566524861, 38566528464 and 38566531516), after the exact dispersion fit (DY-1525),
per-frame stacking masks (DY-1254) and the DY-1518 background mask (DY-1524). Since
DY-1525, local arm64 reductions give the same `XY RES MEDIAN` as CI. The three VIS
dispersion and spatial solution entries were re-recorded on 2026-10-16 from two
identical CI runs (38869883513 and 38869886400), after three blended Th lines were
marked deleted in the VIS line lists (DY-1578). The two response baselines were
re-recorded on 2026-10-18 from six bit-identical CI runs (39165616944, 39165618635,
39165620359, 39165622153, 39165623841 and 39165625784), after the response curve
became a log-space spline (DY-1614). The NIR median fell 8.9%, and every other
response value moved by 4% or less.

The NIR response baseline was re-recorded on 2026-10-19 from six bit-identical CI
runs (39290451388, 39290461991, 39290472137, 39290482158, 39290492461 and
39290503644), after the NIR fit gained wider telluric masks, telluric wing growth
and a smoothing penalty (DY-1647). The NIR median rose 2.8%, 1050 nm rose 2.3%,
1250 nm fell 0.3% and 1650 nm fell 1.3%. The VIS curve moved by about 0.02% and was
left as it is (DY-1648).

The extinction correction became linear instead of a staircase on 2026-10-21 (DY-1684).
In gate run 39616315251 the VIS response median fell 0.44%, 450 nm fell 0.58%, 520 nm
fell 0.25% and 750 nm fell 0.42%. All stay inside their bands and were left as they are.
NIR does not use the extinction correction and is unchanged.

Both standard-star reductions were re-recorded on 2026-10-21 from six bit-identical CI
runs (39680454564, 39680459968, 39680464192, 39680468399, 39680472907 and 39680476407),
after the nod shift-and-add (DY-1674), the variance of the median stack (DY-1675), the
flux-conserving slit shift (DY-1679), the flat-pass sky shifts reused by the
not-flattened pass (DY-1680) and the linear extinction correction (DY-1684). The `SNR
MEDIAN` of both standards rose by about the square root of 2 (VIS 41.2%, NIR 40.1%),
because the stacked nod path now averages A-B and B-A before extraction (DY-1674). Both
standards combined the nod pair (`NOD COMBINED` 1, `NOD COMBINE FALLBACK NUM` 0), so
DY-1675 adds nothing. The VIS response values moved by -0.2% to -0.6% (DY-1684) and the
VIS `EFF MEDIAN` by -0.3%. The NIR response values moved by 0.2% or less: DY-1674 raised
them by up to 0.5% and DY-1679 and DY-1680 took most of that back (DY-1690, DY-1691).

The VIS and the 2025-11-28 NIR spatial solution entries were re-recorded on 2026-10-22
from local arm64 reductions of develop and of the DY-1526 branch, which match CI
exactly since DY-1525. The branch drops multi-pinhole sets that sit off the model by the
same amount in every pinhole, once, on the first fit. It dropped 3 of 131 sets on VIS
(`XY RES MEDIAN` 0.18952 to 0.16849, `GOODLINES FRAC` 0.868533 to 0.844784), 4 of 390
on NIR 2025-11-28 (`XY RES MEDIAN` 0.23585 to 0.22101) and 6 of 443 on NIR 2025-05-14
(0.21581 to 0.21303, inside its band and left as it is).

The two NIR spatial solution entries were re-recorded on 2026-11-06 from six bit-identical
CI runs (42199793267, 42199797269, 42199800679, 42199804834, 42199808749 and 42199812239)
of develop a16739c0, after the rebuilt NIR O10 and O11 multi-pinhole lines and the higher
NIR x fit degrees (DY-1989). `XY RES MEDIAN` fell from 0.21581 to 0.15177 on 2025-05-14
and from 0.22101 to 0.15931 on 2025-11-28, both outside their bands. `GOODLINES FRAC`
moved from 0.555556 to 0.5529 and from 0.458308 to 0.467116. Against gate run 42185090124
of 94478855, the commit before DY-1989, the NIR standard-star response moved by 0.84% or
less and its `EFF MEDIAN` and `SNR MEDIAN` by 0.26% or less. Against their centres the
largest move is -1.2%, at the extrapolated 2020 nm point, 0.24 of its band. All stay inside
their bands and were left as they are.

Seven NIR entries were re-recorded on 2026-11-20 from six bit-identical CI runs
(44753125473, 44753130854, 44753135752, 44753140806, 44753145774 and 44753149843)
of the DY-2322 branch at 3695bd00. The gate had not run since v0.19.1, and develop
b117894e already failed the same checks (runs 44756130842, 44756135404 and 44756140818).
One gate run per merge into develop since then named each cause (DY-2325):

- NIR dispersion solution `XY RES MEDIAN` fell from 0.25505 to 0.2334 (2025-05-14) and from
  0.29097 to 0.2664 (2025-11-28), and `DETLINES NUM` from 611 to 605 and from 603 to 597,
  all at the rebuilt NIR O10 line tables (DY-1970).
- NIR spatial solution `XY RES MEDIAN` fell from 0.15177 to 0.13957 (2025-05-14) and from
  0.15931 to 0.13778 (2025-11-28). The Ritz wavelengths of the NIR multi-pinhole lines
  (DY-2084) gave 92% and 66% of the fall, and DY-1970 the rest.
- NIR standard-star `SNR MEDIAN` went from 70.14 to 99.22. It fell from 70.26 to 62.47 at
  the DY-2194 merge: the data organiser began adding the 15 s master dark to the SOF, and the
  nod recipe took its read noise (12.91 e- against the nominal 7.3 e-), which raised the error
  by 10% with the flux unchanged. The NDIT error model raised it by 1.413, the square root of its
  NDIT of 2 (DY-2317), and the read noise from the median dark pair to 90.08 (DY-2322). The nod
  recipe no longer takes the dark's read noise, which reverses the DY-2194 fall and gives 99.22
  (DY-2335, gate run 44808884027).

Since v0.19.1 the NIR response moved by 0.6% or less and both `EFF MEDIAN` values by 0.1%
or less. Against its centre the 2020 nm response point is now 1.7% low, 0.35 of its band.
All stay inside their bands and were left as they are.

The NIR standard-star `SNR MEDIAN` was re-recorded on 2026-11-20 from six bit-identical CI runs (44837121586,
44837124961, 44837128846, 44837131758, 44837134615 and 44837138301) of the
DY-2341 branch at e5776edb. It fell from 99.22 to 98.73 (-0.49%). The 150 s standard has 96 up-the-ramp samples, so
its read noise is now 7.59 e- from the NDSAMPLES table, not the nominal 7.3 e-. Develop run 44829384479 gave 99.22, so
the move is DY-2341's. The NIR response moved by 0.014% or less and was left as it is.

The four dispersion solution entries were re-recorded on 2026-11-27 from six bit-identical CI runs
(45996048991, 45996053912, 45996065538, 45996069891, 45996074178 and 45996078465) of the DY-2441 branch on
develop 17286ad6. Gate run 45993387529 of 2c169e33 was green, and one gate run per merge into
develop since then named each cause (DY-2441):

- Arc-line detection measures from the first guess and rejects ambiguous stamps (DY-2207). `DETLINES NUM` fell from
  605 to 594 and from 597 to 583 on NIR (2025-05-14 and 2025-11-28), and from 127 to 121 and from 126 to 123 on VIS
  (2025-08-31 and 2025-09-01). `XY RES MEDIAN` went from 0.2334 to 0.22989 and from 0.2664 to 0.26025 on NIR, from
  0.23581 to 0.21701 on VIS 2025-08-31, and rose from 0.19831 to 0.21022 on VIS 2025-09-01. `GOODLINES FRAC` fell by
  0.015 to 0.031.
- The Ar II 2002.881 set left order 10 of the NIR single-pinhole table (DY-2448): `DETLINES NUM` -1 on both NIR arcs.
- The NIST Ritz wavelengths and the 7 DY-2084 set removals in the NIR single-pinhole table (DY-2172): `DETLINES NUM`
  -7 on both NIR arcs, `XY RES MEDIAN` from 0.22989 to 0.19957 and from 0.26025 to 0.24295, and `GOODLINES FRAC` from
  0.821538 to 0.793157 and from 0.823077 to 0.800933.

DY-1717, DY-2173, DY-2171, DY-2170, DY-1928, DY-2424 and DY-2358 did not move them.

17 NIR entries were re-recorded on 2026-11-30 for the order 11 and 12 Hg I 1692.090 nm wavelength and the removed
order 11 Ne I 1716.194 nm set in both NIR pinhole line tables (DY-2484). All of them use one method: new centre = old
centre x (branch value / develop value), the two values from one local run of develop 52288ba0 and one of the branch
on the CI raw data (two runs of each side agreed on every value). The ratio takes out the offset between a Mac and CI
and leaves each earlier drift of develop in place, so a value that already failed on develop still fails. A value the
change did not move was left as it is. The centres are provisional: six CI runs of the branch must confirm them. The
old centre, the ratio and the new centre of each:

- DSOL 2025-05-14 `XY RES MEDIAN`: 0.19957 x 1.005145 = 0.20060
- DSOL 2025-11-28 `XY RES MEDIAN`: 0.24295 x 1.005683 = 0.24433
- DSOL 2025-11-28 `GOODLINES FRAC`: 0.800933 x 0.998059 = 0.799378
- MFLAT 2025-05-14 `INNER ORDER PIX MEAN`: 0.921 x 1.001085 = 0.922
- MFLAT 2025-05-14 `ORDEXP50`: 6382.758 x 1.000245 = 6384.32
- MFLAT 2025-11-28 `INNER ORDER PIX MEAN`: 0.935 x 1.001070 = 0.936
- MFLAT 2025-11-28 `ORDEXP50`: 12719.765 x 0.998995 = 12707.0
- SSOL 2025-05-14 `XY RES MEDIAN`: 0.13957 x 1.012610 = 0.14133
- SSOL 2025-05-14 `GOODLINES FRAC`: 0.5529 x 0.988913 = 0.5468
- SSOL 2025-11-28 `XY RES MEDIAN`: 0.13778 x 0.970201 = 0.13367
- SSOL 2025-11-28 `GOODLINES FRAC`: 0.467116 x 0.997847 = 0.466110
- nod standard 2025-11-28 `SNR MEDIAN`: 98.73 x 1.000306 = 98.76
- nod standard 2025-11-28 response median: 2.3624028979488e-16 x 0.999071 = 2.36021e-16
- nod standard 2025-11-28 response at 1050 nm: 2.966543301877743e-16 x 0.997392 = 2.95881e-16
- nod standard 2025-11-28 response at 1250 nm: 2.813704561775645e-16 x 1.000120 = 2.81404e-16
- nod standard 2025-11-28 response at 1650 nm: 1.8297532492538825e-16 x 1.001132 = 1.83182e-16
- nod standard 2025-11-28 response at 2020 nm: 1.0080307076018144e-16 x 1.001039 = 1.00908e-16

The NIR nod standard `EFF MEDIAN` and `SNR MEDIAN`, and the NIR spatial solution 2025-05-14 `XY RES MEDIAN`, already
fail on develop for earlier merges (DY-2348, DY-2376): the same local run of develop reads 0.1073, 130.91 and 0.13164
against the old 0.1181, 98.73 and 0.13957. The scaling leaves those failures as they are; DY-2376 re-records them below.

The two nod standards and their response curves were re-recorded on 2026-12-07 from six bit-identical CI runs
(47777729058, 47777732985, 47777737047, 47777742765, 47777747025 and 47777751337) of develop d3d39027 (DY-2376). Every
other value in this file stayed inside its band and was left as it is, the provisional DY-2484 centres included: CI
confirms them to 2.7% or less for a level (the 2025-11-28 DSOL `XY RES MEDIAN` reads 0.2377 against 0.24433) and to
0.016 or less for a fraction (the 2025-05-14 SSOL `GOODLINES FRAC` reads 0.623433 against 0.6075). What moved, against
the old centres:

- VIS standard `SNR MEDIAN` 292.84 to 347.83 (+18.8%), and NIR standard `SNR MEDIAN` 98.76 to 130.83 (+32.5%). The
  log-lambda grid (DY-2348) gives bins that share pixels, so the variance of the overlap-weighted mean is lower.
- NIR standard `EFF MEDIAN` 0.1181 to 0.1073 (-9.1%), and VIS 0.1406 to 0.1368 (-2.7%). The curve did not move: the log
  grid samples J, where the efficiency is low, with more bins (DY-2348).
- VIS response: median +0.81%, 450 nm +0.52%, 520 nm +0.41% and 750 nm +5.3% (DY-2485, up to +5%).
- NIR response: median -3.1%, 1050 nm -0.4%, 1250 nm -0.5%, 1650 nm +9.4% and the extrapolated 2020 nm point +17.8%
  (DY-2485; develop 51219be6 gave +10% at 1650 nm and +21% at 2020 nm. The DY-2507 centres of 2026-12-02 and DY-2609
  sit on top). Against the centres from before DY-2507 the 1650 nm point is +10.2% and the 2020 nm point +18.7%.
"""

from __future__ import annotations

import logging
import sqlite3
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from soxspipe.commonutils.flux_calibration import _calculate_flux_calibration, load_response_factors
from tests.real_data.reporting import report

pytestmark = pytest.mark.real_data

# A LEVEL, RESIDUAL OR RMS MAY DRIFT BY THIS FRACTION ACROSS RUNNER HARDWARE
LEVEL_REL = 0.05
FRACTION_ABS = 0.02


@dataclass(frozen=True)
class Band:
    """An approved value and how far a run may land from it."""

    centre: float
    relTol: float = 0.0
    absTol: float = 0.0


def level(centre: float) -> Band:
    """A level, residual or RMS value, held to `LEVEL_REL`."""
    return Band(centre, relTol=LEVEL_REL)


def fraction(centre: float) -> Band:
    """A fraction, held to `FRACTION_ABS`."""
    return Band(centre, absTol=FRACTION_ABS)


def count(centre: int) -> Band:
    """A count, held exactly."""
    return Band(float(centre))


@dataclass(frozen=True)
class QcBaseline:
    """The approved QC values of one reduced SOF."""

    recipe: str
    sofName: str
    values: Mapping[str, Band]


@dataclass(frozen=True)
class ResponseBaseline:
    """The approved response curve of one standard-star reduction, in flux per count per second."""

    sofName: str
    gridStart: float
    gridStop: float
    median: Band
    # WAVELENGTH IN NM TO THE APPROVED CURVE VALUE THERE
    points: Mapping[float, Band]


QC_BASELINES: tuple[QcBaseline, ...] = (
    QcBaseline(
        recipe="soxs-mbias",
        sofName="20250831T021035_VIS_1X1_1_MBIAS_SOXS.sof",
        values={
            "MBIAS MEDIAN": level(644.498976493901),
            "MASTER RON": level(1.82982501991057),
        },
    ),
    QcBaseline(
        recipe="soxs-mbias",
        sofName="20250901T100431_VIS_1X1_1_MBIAS_SOXS.sof",
        values={
            "MBIAS MEDIAN": level(643.710507724261),
            "MASTER RON": level(1.68993050289757),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20250514T120301_NIR_3_MDARK_5_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(-0.94981895210743),
            "HOTPIX FRAC": fraction(0.008368),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20250514T120422_NIR_3_MDARK_10_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(-1.61726377464756),
            "HOTPIX FRAC": fraction(0.008138),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20250514T120611_NIR_3_MDARK_15_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(-0.635831097712049),
            "HOTPIX FRAC": fraction(0.007809),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20251128T105414_NIR_3_MDARK_2_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(-1.58572523045206),
            "HOTPIX FRAC": fraction(0.008151),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20251128T105637_NIR_3_MDARK_10_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(0.403825461475081),
            "HOTPIX FRAC": fraction(0.008577),
        },
    ),
    QcBaseline(
        recipe="soxs-mdark",
        sofName="20251128T105827_NIR_3_MDARK_15_0S_SOXS.sof",
        values={
            "MDARK MEDIAN": level(-1.73318660216511),
            "HOTPIX FRAC": fraction(0.008408),
        },
    ),
    QcBaseline(
        recipe="soxs-disp-solution",
        sofName="20250514T121150_NIR_3_DSOL_PINHOLE_15_0S_SOXS.sof",
        values={
            # 0.25505 AND 611 UNTIL 2026-11-20 (DY-1970); 0.2334, 0.835616 AND 605 UNTIL 2026-11-27 (DY-2441)
            "XY RES MEDIAN": level(0.20060),
            "GOODLINES FRAC": fraction(0.793157),
            "DETLINES NUM": count(586),
        },
    ),
    QcBaseline(
        recipe="soxs-disp-solution",
        sofName="20250831T030313_VIS_1X1_1_DSOL_PINHOLE_30_0S_SOXS.sof",
        values={
            # 0.23581, 0.931298 AND 127 UNTIL 2026-11-27 (DY-2441)
            "XY RES MEDIAN": level(0.21701),
            "GOODLINES FRAC": fraction(0.900763),
            "DETLINES NUM": count(121),
        },
    ),
    QcBaseline(
        recipe="soxs-disp-solution",
        sofName="20250901T105805_VIS_1X1_1_DSOL_PINHOLE_30_0S_SOXS.sof",
        values={
            # 0.19831, 0.931298 AND 126 UNTIL 2026-11-27 (DY-2441)
            "XY RES MEDIAN": level(0.21022),
            "GOODLINES FRAC": fraction(0.908397),
            "DETLINES NUM": count(123),
        },
    ),
    QcBaseline(
        recipe="soxs-disp-solution",
        sofName="20251128T122146_NIR_3_DSOL_PINHOLE_15_0S_SOXS.sof",
        values={
            # 0.29097 AND 603 UNTIL 2026-11-20 (DY-1970); 0.2664, 0.838661 AND 597 UNTIL 2026-11-27 (DY-2441)
            "XY RES MEDIAN": level(0.24433),
            "GOODLINES FRAC": fraction(0.799378),
            "DETLINES NUM": count(575),
        },
    ),
    QcBaseline(
        recipe="soxs-order-centres",
        sofName="20250514T091410_NIR_3_OLOC_QTH_PINHOLE_10_0S_SOXS.sof",
        values={
            "N ORDERS": count(15),
            "SAMPLES DET FRAC": fraction(0.971),
            "Y RES SD": level(0.042),
        },
    ),
    QcBaseline(
        recipe="soxs-order-centres",
        sofName="20250831T024046_VIS_1X1_1_OLOC_QTH_PINHOLE_10_0S_SOXS.sof",
        values={
            "N ORDERS": count(4),
            "SAMPLES DET FRAC": fraction(0.935),
        },
    ),
    QcBaseline(
        recipe="soxs-order-centres",
        sofName="20250901T103524_VIS_1X1_1_OLOC_QTH_PINHOLE_10_0S_SOXS.sof",
        values={
            "N ORDERS": count(4),
            "SAMPLES DET FRAC": fraction(0.94),
        },
    ),
    QcBaseline(
        recipe="soxs-order-centres",
        sofName="20251128T121139_NIR_3_OLOC_QTH_PINHOLE_10_0S_SOXS.sof",
        values={
            "N ORDERS": count(15),
            "SAMPLES DET FRAC": fraction(0.987),
            "Y RES SD": level(0.044),
        },
    ),
    QcBaseline(
        recipe="soxs-mflat",
        sofName="20250514T085927_NIR_3_MFLAT_QTH_SLIT1_0_3_75S_SOXS.sof",
        values={
            "INNER ORDER PIX MEAN": level(0.922),
            "COLDPIX FRAC": fraction(0.008368),
            "N LOW SENS": count(0),
            "ORDEXP50": level(6384.32),
        },
    ),
    QcBaseline(
        recipe="soxs-mflat",
        sofName="20250831T023807_VIS_1X1_1_MFLAT_QTH_SLIT5_0_2_0S_SOXS.sof",
        values={
            "INNER ORDER PIX MEAN": level(0.971),
            "COLDPIX FRAC": fraction(0.005784),
            "ORDEXP50": level(3883.01),
        },
    ),
    QcBaseline(
        recipe="soxs-mflat",
        sofName="20250901T103245_VIS_1X1_1_MFLAT_QTH_SLIT5_0_2_0S_SOXS.sof",
        values={
            "INNER ORDER PIX MEAN": level(0.97),
            "COLDPIX FRAC": fraction(0.004902),
            "ORDEXP50": level(3902.36),
        },
    ),
    QcBaseline(
        recipe="soxs-mflat",
        sofName="20251128T114919_NIR_3_MFLAT_QTH_SLIT1_5_2_5S_SOXS.sof",
        values={
            "INNER ORDER PIX MEAN": level(0.936),
            "COLDPIX FRAC": fraction(0.008151),
            "N LOW SENS": count(0),
            "ORDEXP50": level(12707.0),
        },
    ),
    QcBaseline(
        recipe="soxs-spat-solution",
        sofName="20250514T121227_NIR_3_SSOL_MULTPIN_15_0S_SOXS.sof",
        values={
            # 0.15177 UNTIL 2026-11-20 (DY-2084, DY-1970)
            "XY RES MEDIAN": level(0.14133),
            # 0.5468 UNTIL 2026-12-02 (DY-2507)
            "GOODLINES FRAC": fraction(0.6075),
            "PINHOLE COUNT MIN": count(9),
        },
    ),
    QcBaseline(
        recipe="soxs-spat-solution",
        sofName="20250831T030421_VIS_1X1_1_SSOL_MULTPIN_30_0S_SOXS.sof",
        values={
            "XY RES MEDIAN": level(0.16849),
            "GOODLINES FRAC": fraction(0.844784),
            "PINHOLE COUNT MIN": count(9),
        },
    ),
    QcBaseline(
        recipe="soxs-spat-solution",
        sofName="20251128T122217_NIR_3_SSOL_MULTPIN_15_0S_SOXS.sof",
        values={
            # 0.15931 UNTIL 2026-11-20 (DY-2084, DY-1970)
            # 0.13367 UNTIL 2026-12-02 (DY-2507)
            "XY RES MEDIAN": level(0.14656),
            # 0.46611 UNTIL 2026-12-02 (DY-2507)
            "GOODLINES FRAC": fraction(0.555247),
            "PINHOLE COUNT MIN": count(9),
        },
    ),
    QcBaseline(
        recipe="soxs-nod-std",
        sofName="20250901T030144_VIS_1X1_1_NOD_STD_FLUX_SLIT5_0_300_0S_SOXS.sof",
        values={
            # 0.1406 UNTIL 2026-12-07 (DY-2348)
            "EFF MEDIAN": level(0.1368),
            # 167.53 UNTIL 2026-10-16; 207.34 IN CI RUNS 38915352201 AND 38915356992 AND ON develop
            # ITSELF (38918109330), SO THE MOVE PREDATES DY-1612. 292.84 FROM 2026-10-21 (DY-1674)
            # UNTIL 2026-12-07 (DY-2348)
            "SNR MEDIAN": level(347.83),
            "N ORDERS": count(4),
        },
    ),
    QcBaseline(
        recipe="soxs-nod-std",
        sofName="20251128T030328_NIR_3_NOD_STD_FLUX_SLIT5_0_150_0S_SOXS.sof",
        values={
            # 0.1181 UNTIL 2026-12-07 (DY-2348)
            "EFF MEDIAN": level(0.1073),
            # 70.14 UNTIL 2026-11-20 (DY-2194, DY-2317, DY-2322); 99.22 UNTIL DY-2341; 98.76 UNTIL 2026-12-07 (DY-2348)
            "SNR MEDIAN": level(130.83),
            "N ORDERS": count(15),
        },
    ),
)

RESPONSE_BASELINES: tuple[ResponseBaseline, ...] = (
    ResponseBaseline(
        sofName="20250901T030144_VIS_1X1_1_NOD_STD_FLUX_SLIT5_0_300_0S_SOXS.sof",
        gridStart=400.0,
        gridStop=800.0,
        # MEDIAN 6.631187603114011e-16 AND POINTS 2.535990712539509e-16, 4.413322319722507e-16 AND
        # 1.007297831677685e-15 UNTIL 2026-12-07 (DY-2485)
        median=level(6.684857206433013e-16),
        points={
            450.0: level(2.5492726691308057e-16),
            520.0: level(4.4316138587361354e-16),
            750.0: level(1.0603251493936871e-15),
        },
    ),
    ResponseBaseline(
        sofName="20251128T030328_NIR_3_NOD_STD_FLUX_SLIT5_0_150_0S_SOXS.sof",
        gridStart=1000.0,
        gridStop=1800.0,
        # MEDIAN 2.36021e-16 AND POINTS 2.95881e-16, 2.81404e-16, 1.83182e-16, 1.00908e-16
        # UNTIL 2026-12-02 (DY-2507); MEDIAN 2.37073e-16 AND POINTS 2.95982e-16, 2.81456e-16, 1.84528e-16,
        # 1.01645e-16 UNTIL 2026-12-07 (DY-2485)
        median=level(2.298003366436396e-16),
        points={
            1050.0: level(2.94830639058082e-16),
            1250.0: level(2.800637844534572e-16),
            1650.0: level(2.018577302045564e-16),
            # EXTRAPOLATED, MASKED-REGION GUARD: 2020 NM LIES INSIDE A DY-1647 K-BAND TELLURIC
            # MASK, SO NO DATA CONSTRAIN THE CURVE HERE (DY-1712)
            2020.0: level(1.1972989508083107e-16),
        },
    ),
)

# THE RECIPES WHOSE SOFS THE TABLE ABOVE MUST COVER IN FULL. THE SCIENCE RECIPES HAVE
# THEIR OWN BASELINE FILES
BASELINED_RECIPES = (
    "soxs-mbias",
    "soxs-mdark",
    "soxs-disp-solution",
    "soxs-order-centres",
    "soxs-mflat",
    "soxs-spat-solution",
    "soxs-nod-std",
)


def _connect_read_only(workspacePath: Path) -> sqlite3.Connection:
    # READ-ONLY, SO A MISSING DATABASE RAISES INSTEAD OF BEING CREATED EMPTY
    return sqlite3.connect(f"{(workspacePath / 'soxspipe.db').as_uri()}?mode=ro", uri=True)


def test_every_calibration_and_standard_star_sof_has_a_baseline(reduced_workspace: Path) -> None:
    connection = _connect_read_only(reduced_workspace)
    try:
        reducedRows = connection.execute("SELECT DISTINCT soxspipe_recipe, sof_name FROM quality_control").fetchall()
    finally:
        connection.close()
    reduced = {(recipe, sofName) for recipe, sofName in reducedRows if recipe in BASELINED_RECIPES}
    baselined = {(baseline.recipe, baseline.sofName) for baseline in QC_BASELINES}
    # A SOF THE GATE STOPS REDUCING, OR A NEW ONE WITHOUT A BASELINE, FAILS HERE
    assert reduced == baselined, (
        f"reduced but not baselined: {reduced - baselined}; baselined but not reduced: {baselined - reduced}"
    )


@pytest.mark.parametrize("baseline", QC_BASELINES, ids=lambda baseline: baseline.sofName)
def test_calibration_qc_matches_approved_baseline(reduced_workspace: Path, baseline: QcBaseline) -> None:
    qcNames = tuple(baseline.values)
    connection = _connect_read_only(reduced_workspace)
    try:
        # ONLY THE WHOLE-PRODUCT VALUE: SOME QCS ALSO HAVE ONE ROW PER ORDER
        sofRows = connection.execute(
            "SELECT qc_name, qc_value FROM quality_control "
            "WHERE soxspipe_recipe = ? AND sof_name = ? AND qc_order = '-1'",
            (baseline.recipe, baseline.sofName),
        ).fetchall()
    finally:
        connection.close()
    qcRows = [(name, value) for name, value in sofRows if name in baseline.values]

    # ONE ROW PER QC NAME: A DUPLICATE OR A MISSING ROW FAILS HERE RATHER THAN BEING SILENTLY COLLAPSED
    assert sorted(name for name, _ in qcRows) == sorted(qcNames)
    measured = {name: float(value) for name, value in qcRows}
    for name in qcNames:
        report(f"{baseline.sofName} {name}", measured[name])
    for name, band in baseline.values.items():
        assert measured[name] == pytest.approx(band.centre, rel=band.relTol, abs=band.absTol), name


def _response_curve(responsePath: Path, wavelengths: np.ndarray) -> np.ndarray:
    """Evaluate the response function on a wavelength grid, the way `flux_calibration` applies it."""
    responseFactors = load_response_factors(str(responsePath), wavelengths, logging.getLogger(__name__))
    # ONE COUNT PER SECOND WITH NO EXTINCTION, SO THE RESULT IS THE FLUX ONE COUNT PER SECOND STANDS FOR
    return np.asarray(
        _calculate_flux_calibration(1.0, exposureTime=1.0, responseFactors=responseFactors, extinctionFactors=1.0),
        dtype=float,
    )


@pytest.mark.parametrize("baseline", RESPONSE_BASELINES, ids=lambda baseline: baseline.sofName)
def test_standard_star_response_curve_matches_approved_baseline(
    reduced_workspace: Path, baseline: ResponseBaseline
) -> None:
    stem = baseline.sofName.removesuffix(".sof")
    responsePaths = list(reduced_workspace.rglob(f"{stem}_RESP.fits"))
    assert len(responsePaths) == 1, f"expected one response product for {stem}, found {responsePaths}"

    grid = np.arange(baseline.gridStart, baseline.gridStop + 0.5, 1.0)
    curveMedian = float(np.median(_response_curve(responsePaths[0], grid)))
    pointWavelengths = np.array(sorted(baseline.points))
    pointValues = dict(
        zip(pointWavelengths.tolist(), _response_curve(responsePaths[0], pointWavelengths).tolist(), strict=True)
    )
    report(f"{stem} response median", curveMedian)
    for wavelength, value in pointValues.items():
        report(f"{stem} response at {wavelength:g} nm", value)

    assert curveMedian == pytest.approx(baseline.median.centre, rel=baseline.median.relTol, abs=baseline.median.absTol)
    for wavelength, band in baseline.points.items():
        assert pointValues[wavelength] == pytest.approx(band.centre, rel=band.relTol, abs=band.absTol), wavelength
