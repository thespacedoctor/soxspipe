"""With the shipped stare settings, ``subtract_sky.subtract`` gives the products recorded for DY-1977 on 4edec12b.

The golden file ``data/subtract_sky_default_golden_4edec12b_dy1977.npz`` holds the sky model, the sky-subtracted frame,
its ``ERRS`` and its mask for each arm, for the synthetic frame built here. It was recorded from develop cff556ae and
re-recorded for DY-2081 (the VIS arrays: the pre-fit clip no longer retries once it clips about half the pixels
Gaussian sky noise would; the fix does not change the NIR arrays, the VIS ``ERRS`` or the VIS mask) and for DY-2079
(below). The frame has two orders. Order 12 holds a star, sky lines and cosmic rays, and order 13 holds sky lines and
cosmic rays, so the rolling clip, the object masking, the DY-1972 skyline restore, the object-wing correction and
the DY-1973 error inflation (NIR, and VIS since DY-2436) all act on it.

The frame has 96 slit pixels per column and 100 cosmic rays per order. It had 24 slit pixels and 25 cosmic rays when the
file was recorded from a151d6c5. At 24 pixels the pre-fit clip can flag every pixel of a sky-line core in the VIS arm,
and the sky model then loses the line. Which lines it loses changes with the clip settings, so the old file pinned a
lossy state (DY-2118). At 96 pixels per column every line is held.

The geometry changes every array, the NIR arrays and ``ERRS`` included: the frame is 192 rows (was 48), and the noise
draw and the cosmic rays are new. The sizes stay close. The NIR ``ERRS`` are at most 1.47 times the input error (was
1.39) and 48% of the pixels are above 1.01 times it (was 41%). The VIS ``ERRS`` equal the input error, as before. The
median sky model is 20.1 e- in NIR and 20.1 e- in VIS (was 19.9 and 20.0 e-), and the highest is 1520 e- in NIR and
1525 e- in VIS (was 1515 and 1513 e-). The golden file is 1.3 MB (was 0.33 MB).

The DY-2081 fix changes the VIS sky model and sky-subtracted frame only: by 0.58 e- at the median and 106 e- at most
(1690 of 76800 pixels move by more than 10 e-). In order 13 the mean of (model - true sky) over the input error goes
from -0.210 to -0.021, because the clip no longer removes the high tail of the noise. Order 12 moves from +0.004 to
+0.015.

No VIS order retries its pre-fit clip on this frame under the fix, so the unit tests pin the retry, not this file. The
DY-1972 skyline restore was then NIR-only by default, so the VIS arm had no restore until DY-2582 (below).

DY-2079 re-recorded the file on f33c0e7b (develop with the DY-2081 clip fix) because the object-wing model now measures
its profile in up to 6 wavelength chunks. Only order 12, the star order, changes, in both arms. Against the f33c0e7b
file (pixels counted where the change exceeds 1e-3, both medians signed as new minus old):

- NIR sky model and sky-subtracted frame: 37909 and 37911 of 76800 pixels change, by at most 0.28 e- (+0.23 up, -0.28
  down). The median change over the changed pixels is +0.021 e- in the model and -0.021 e- in the subtracted frame.
- NIR ``ERRS``: 23626 pixels change, by at most 2.46 e- (+2.03 up, -2.46 down). The median signed change is -0.0023 e-
  and the median size is 0.098 e-, because the DY-1973 inflation follows the residuals of the new sky model.
- VIS sky model and sky-subtracted frame: 38055 and 38054 pixels change, by at most 0.25 e- (+0.25 up, -0.20 down). The
  median signed change is -0.003 e- in the model and +0.003 e- in the subtracted frame.
- The VIS ``ERRS`` and both masks do not change. The model still holds every sky line in both orders.

DY-1977 re-recorded the file on 4edec12b (develop with DY-2290) because the shipped VIS knot settings changed:
``starting_points_per_knot`` 1000 to 500 in ``soxs-stare`` and ``soxs-stare-std``, ``min_points_per_knot`` 15 to 20 in
``soxs-stare`` and 155 to 77 in ``soxs-stare-std``. The NIR arrays, the VIS ``ERRS`` and both masks are identical to the
DY-2079 file, bit for bit, so the NDIT weights (this frame has no NDIT card) and the NIR settings did not move them.
Only the VIS sky model and sky-subtracted frame change, in 76145 and 76144 of 76800 pixels where the change exceeds
1e-3, by at most 4.4 e- (+4.0 up, -4.4 down). The median signed change over those pixels is +0.019 e- in the model and
-0.019 e- in the subtracted frame, and no pixel moves by more than 10 e-. The model still holds every sky line in both
orders.

DY-2436 turned the DY-1973 error inflation on for the shipped VIS stare settings (and for a SOXS VIS arm whose
settings lack the key), so only the VIS ``ERRS`` array was re-recorded, on the DY-2436 branch. The VIS model,
sky-subtracted and mask arrays and all the NIR arrays are bit-identical to the stored file, and only ``VIS_errs``
changed. (Re-running the synthetic frame gives the VIS model and subtracted frame to within 6.1e-05 e- and 3.0e-05 e-,
which is float32 rounding.) The VIS ``ERRS`` are now at most 1.43 times the input error, 48% of the pixels are above
1.01 times it (as NIR), and the median ratio is 1.007.

DY-2505 re-recorded the file on its prototype branch, because the sky fit no longer reads ``starting_points_per_knot``:
the starter knots stay as the coarse base and a noise-gated split adds the knots where the residual is not noise. Every
array except the masks changes. Against the stored file, where the change exceeds 1e-3:

- NIR sky model and sky-subtracted frame: 76605 of 76800 pixels change, by at most 9.6 e- (+9.6 up, -6.6 down). The
  median change over those pixels is -0.025 e- in the model.
- VIS sky model and sky-subtracted frame: 76176 pixels change, by at most 4.4 e- (+4.4 up, -4.0 down). The median
  change is -0.011 e- in the model.
- ``ERRS``: 45233 NIR and 44091 VIS pixels change, by at most 3.3 e- and 1.9 e-, because the DY-1973 inflation follows
  the residuals of the new sky model.
- Against the true sky, in units of the input error (mean and rms of model minus truth): NIR order 12 goes from
  +0.038/0.130 to +0.033/0.100 and order 13 from -0.013/0.093 to -0.013/0.104. VIS order 12 goes from +0.020/0.115 to
  +0.015/0.111 and order 13 from -0.021/0.123 to -0.021/0.119.

DY-2582 re-recorded the VIS arrays, because the DY-1972 skyline restore is now on by default for a SOXS VIS slit of
1.5 arcsec or less, and this frame is SLIT1.0. The NIR arrays and both masks are bit-identical. Against the stored
file, where the change exceeds 1e-3:

- VIS sky model and sky-subtracted frame: 73707 of 76800 pixels change, by at most 32.4 e- (+32.4 up, -12.9 down). The
  median change over those pixels is -0.006 e- in the model.
- VIS ``ERRS``: 45803 pixels change, by at most 7.8 e-, because the DY-1973 inflation follows the residuals of the new
  sky model.
- Against the true sky, in units of the input error (mean and rms of model minus truth): VIS order 12 goes from
  +0.015/0.111 to +0.013/0.107 and order 13 from -0.021/0.119 to -0.011/0.103.

DY-2601 re-recorded both mask arrays only, because the sky-subtracted frame now masks the pixels the b-spline residual
clip flagged above the sky model. The masks had no pixel set. They now have 23 (NIR) and 24 (VIS) pixels set, and every
one is a synthetic cosmic ray. No pixel left the masks. The model, sky-subtracted and ``ERRS`` arrays of both arms are
the stored arrays, and re-running the frame gives them to within 6.1e-05 e-, which is float32 rounding. The other
cosmic rays (about 160 per arm off the star) stay unmasked, because the pre-fit clip already excludes them from the fit,
so the b-spline clip never tests them.

DY-2622 re-recorded both mask arrays only, because the pixels the pre-fit clip removed outside the object are now
tested against the final sky model, high side only, at the residual-clip limit. The NIR mask gains 134 pixels (23 to
157) and the VIS mask 115 (24 to 139). Every one is a synthetic cosmic ray, and no pixel left either mask. The model,
sky-subtracted and ``ERRS`` arrays of both arms are the stored arrays, and re-running the frame gives them to within
6.1e-05 e-, which is float32 rounding. Each cosmic ray left unmasked lies in an object slit range (found from the
pooled orders, so it covers the sky order too) or in the clipped slit edges, which the new test leaves out.

DY-2651 re-recorded both mask arrays only, because the pre-fit-clip test of DY-2622 now also leaves out every pixel
within 3 arcsec (``FAR_SLIT_ARCSEC``) of the order's own object centre, the peak of the order's median profile above
the final sky model. The NIR mask loses 66 pixels (157 to 91) and the VIS mask 72 (139 to 67), and no pixel joined
either mask. In the star order the pixels that left lie within 3 arcsec of the star (centre 0.4 arcsec). The sky order
has no object, so its profile peak is a noise bin, and the rays within 3 arcsec of it left the mask too (NIR -5.3 to
-1.1 arcsec, VIS -4.1 to -0.4 arcsec). The model, sky-subtracted and ``ERRS`` arrays of both arms are the stored arrays.

DY-2738 re-recorded both mask arrays only, because the pixels the b-spline residual clip flagged above the sky model
(DY-2601) are now also left unmasked within 3 arcsec of the order's own object centre. The NIR mask loses 11 pixels (91
to 80) and the VIS mask 13 (67 to 54), and no pixel joined either mask. Every one that left is a synthetic cosmic ray
within 3 arcsec of the order's centre, five per arm in the star order and the rest near the sky order's noise peak. The
model, sky-subtracted and ``ERRS`` arrays of both arms are the stored arrays, and re-running the frame gives them to
within 6.1e-05 e-.

The file pins the default sky subtraction. To re-record it, run ``record_golden(path, log, workDir)`` with ``soxspipe``
imported from a checkout of the commit that is the new reference and this module imported from its file path. ``log`` is
the ``log`` fixture of ``tests/conftest.py`` or any object with ``print``, ``debug`` and ``warning``. Recording from
the DY-1977 commit reproduces every array of the file. Re-record it only on purpose: a failure here means the default
sky subtraction changed.
"""

from __future__ import annotations

import importlib
from contextlib import ExitStack
from pathlib import Path
from typing import Any
from unittest import mock

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.subtract_sky import subtract_sky
from tests.factories import instrument_header
from tests.factories.shipped_settings import shipped_settings
from tests.factories.sky_stubs import no_order_windows

pytestmark = pytest.mark.unit

GOLDEN_FILE = Path(__file__).parent / "data" / "subtract_sky_default_golden_4edec12b_dy1977.npz"
ARMS = ("NIR", "VIS")
PRODUCTS = ("model", "subtracted", "errs", "mask")
STAR_ORDER = 12
SKY_ORDER = 13
COLUMNS = 400
SLIT_PIXELS = 96
SLIT_HALF_LENGTH = 5.5
SKY_LEVEL = 20.0
READ_NOISE = 3.3
# THE SOXS NIR DETECTOR READ NOISE (E-) THE GOLDEN FILE WAS RECORDED WITH. THE SKY FIT TAKES IT AS A GIVEN VALUE, SO THE
# FILE DOES NOT MOVE WHEN THE DETECTOR-PARAMETER READ NOISE IS RE-MEASURED (DY-2341 CHANGED IT FROM 7.3 TO 7.55)
NIR_GOLDEN_READ_NOISE = 7.3
STAR_CENTRE = 0.4
STAR_FWHM = 1.0
STAR_FLUX_PER_COLUMN = 3000.0
MOFFAT_BETA = 4.765
# (CENTRE COLUMN, PEAK IN E-) OF THE GAUSSIAN SKY LINES, AND THEIR SIGMA IN COLUMNS
SKY_LINES = ((60.0, 400.0), (150.5, 1500.0), (240.0, 120.0), (330.2, 800.0))
SKY_LINE_SIGMA_COLUMNS = 1.5
COSMIC_COUNT = 100
COSMIC_FLUX = 600.0
FRAME_SHAPE = (2 * SLIT_PIXELS, COLUMNS)
# ERROR OF THE FRAME PIXELS THAT NO ORDER COVERS
OFF_ORDER_ERROR = 5.0
# THE GOLDEN FILE STORES FLOAT32 TO STAY SMALL. THE TOLERANCE IS FAR BELOW THE NOISE (ABOUT 5 E-) AND WIDE ENOUGH FOR
# THAT ROUNDING AND FOR FLOATING-POINT DIFFERENCES OF THE LINEAR ALGEBRA BETWEEN MACHINES
ABSOLUTE_TOLERANCE = 1e-4
RELATIVE_TOLERANCE = 1e-6

subtractSkyModule = importlib.import_module("soxspipe.commonutils.subtract_sky")


def _sky_settings(arm: str) -> dict[str, Any]:
    """The shipped SOXS stare sky-subtraction settings of the arm, with the QC plot turned off."""
    settings = shipped_settings("soxs_default_settings.yaml")
    skySettings = settings["soxs-stare"][arm.lower()]["sky-subtraction"]
    skySettings["sky_model_qc_plot"] = False
    return skySettings


def _true_sky(tiltedColumn: np.ndarray) -> np.ndarray:
    """The noiseless sky (e-) at each tilted column: the flat level plus the Gaussian sky lines."""
    sky = np.full(tiltedColumn.size, SKY_LEVEL)
    for centre, peak in SKY_LINES:
        sky += peak * np.exp(-0.5 * ((tiltedColumn - centre) / SKY_LINE_SIGMA_COLUMNS) ** 2)
    return sky


def _order(order: int, starFluxPerColumn: float, firstRow: int, seed: int) -> pd.DataFrame:
    """One synthetic order: a flat sky, Gaussian sky lines, a Moffat star along the slit and noise."""
    rng = np.random.default_rng(seed)
    column, slitPixel = np.meshgrid(np.arange(COLUMNS), np.arange(SLIT_PIXELS), indexing="ij")
    column = column.ravel()
    slitPixel = slitPixel.ravel()
    slitGrid = np.linspace(-SLIT_HALF_LENGTH, SLIT_HALF_LENGTH, SLIT_PIXELS)
    slitPosition = slitGrid[slitPixel]
    # THE SLIT IS TILTED A LITTLE AGAINST THE WAVELENGTH AXIS, SO NEIGHBOURING COLUMNS INTERLEAVE IN WAVELENGTH
    tiltedColumn = column + 0.2 * slitPosition
    sky = _true_sky(tiltedColumn)
    alpha = STAR_FWHM / (2.0 * np.sqrt(2.0 ** (1.0 / MOFFAT_BETA) - 1.0))
    profile = (1.0 + ((slitGrid - STAR_CENTRE) / alpha) ** 2) ** -MOFFAT_BETA
    star = starFluxPerColumn * (profile / profile.sum())[slitPixel]
    noiseless = sky + star
    error = np.sqrt(noiseless + READ_NOISE**2)
    flux = noiseless + rng.standard_normal(noiseless.size) * error
    cosmics = rng.choice(flux.size, size=COSMIC_COUNT, replace=False)
    flux[cosmics] += COSMIC_FLUX
    return pd.DataFrame(
        {
            # THE 2D MAP STORES THE ORDER NUMBER AS A FLOAT
            "order": float(order),
            "x": column,
            "y": slitPixel + firstRow,
            "wavelength": 1000.0 + 0.02 * tiltedColumn + 20.0 * (order - STAR_ORDER),
            "slit_position": slitPosition,
            "flux": flux,
            "error": error,
            "mask": False,
        }
    )


def _map_table() -> pd.DataFrame:
    star = _order(STAR_ORDER, STAR_FLUX_PER_COLUMN, firstRow=0, seed=2055)
    sky = _order(SKY_ORDER, 0.0, firstRow=SLIT_PIXELS, seed=2056)
    return pd.concat([star, sky], ignore_index=True)


def _input_error(mapTable: pd.DataFrame) -> np.ndarray:
    error = np.full(FRAME_SHAPE, OFF_ORDER_ERROR)
    error[mapTable["y"], mapTable["x"]] = mapTable["error"]
    return error


def _object_frame(mapTable: pd.DataFrame, arm: str, headerOverrides: dict[str, Any] | None = None) -> CCDData:
    data = np.zeros(FRAME_SHAPE)
    data[mapTable["y"], mapTable["x"]] = mapTable["flux"]
    error = _input_error(mapTable)
    slitKeyword = "ESO INS NISE NAME" if arm == "NIR" else "ESO INS VISE NAME"
    return CCDData(
        data,
        unit=u.electron,
        mask=np.zeros(FRAME_SHAPE, dtype=bool),
        uncertainty=StdDevUncertainty(error),
        meta=instrument_header(arm=arm, overrides={slitKeyword: "SLIT1.0", **(headerOverrides or {})}),
    )


def run_default_subtract(
    log: Any, arm: str, workDir: Path, headerOverrides: dict[str, Any] | None = None
) -> dict[str, np.ndarray]:
    """Run ``subtract`` on the synthetic frame with the shipped settings of the arm; return its products."""
    return run_default_subtractor(log, arm, workDir, headerOverrides)[1]


def run_default_subtractor(
    log: Any, arm: str, workDir: Path, headerOverrides: dict[str, Any] | None = None
) -> tuple[subtract_sky, dict[str, np.ndarray]]:
    """Run ``subtract`` as ``run_default_subtract`` does; return the subtractor and the products.

    ``headerOverrides`` are added to the header of the object frame, for example ``{"DET_NDIT": 4}``.
    """
    mapTable = _map_table()
    with ExitStack() as stack:
        stack.enter_context(
            mock.patch.object(
                subtractSkyModule,
                "twoD_disp_map_image_to_dataframe",
                lambda **_: (mapTable.copy(), np.zeros(FRAME_SHAPE, dtype=bool)),
            )
        )
        stack.enter_context(mock.patch.object(subtractSkyModule, "quicklook_image", lambda **_: None))
        stack.enter_context(mock.patch.object(subtractSkyModule, "read_spectral_format", no_order_windows))
        stack.enter_context(mock.patch.object(subtractSkyModule, "filenamer", lambda **_: "SYNTHETIC.fits"))
        stack.enter_context(
            mock.patch.object(toolkit, "utility_setup", lambda **_: (str(workDir / "qc"), str(workDir / "products")))
        )
        subtractor = subtract_sky(
            log=log,
            settings={"instrument": "soxs"},
            recipeSettings={"sky-subtraction": _sky_settings(arm)},
            objectFrame=_object_frame(mapTable, arm, headerOverrides),
            twoDMap="two-d-map.fits",
            qcTable=pd.DataFrame(),
            productsTable=pd.DataFrame(),
            ron=NIR_GOLDEN_READ_NOISE if arm == "NIR" else None,
        )
        model, subtracted, _, _, _ = subtractor.subtract()
    return subtractor, {
        "model": np.asarray(model.data, dtype=float),
        "subtracted": np.asarray(subtracted.data, dtype=float),
        "errs": np.asarray(subtracted.uncertainty.array, dtype=float),
        "mask": np.asarray(subtracted.mask, dtype=bool),
    }


def record_golden(path: Path, log: Any, workDir: Path) -> None:
    """Write the golden products of both arms to ``path``; run it only from the reference commit."""
    arrays = {}
    for arm in ARMS:
        for name, values in run_default_subtract(log, arm, workDir / arm).items():
            arrays[f"{arm}_{name}"] = values if values.dtype == bool else values.astype(np.float32)
    np.savez_compressed(path, **arrays)


@pytest.fixture(scope="module")
def golden() -> dict[str, np.ndarray]:
    with np.load(GOLDEN_FILE) as stored:
        return {key: stored[key] for key in stored.files}


@pytest.mark.parametrize("arm", ARMS)
def test_the_default_subtract_matches_the_recorded_products(
    log: Any, tmp_path: Path, golden: dict[str, np.ndarray], arm: str
) -> None:
    # ARRANGE
    expected = {name: golden[f"{arm}_{name}"] for name in PRODUCTS}

    # ACT
    products = run_default_subtract(log, arm, tmp_path)

    # ASSERT
    np.testing.assert_array_equal(products["mask"], expected["mask"])
    for name in ("model", "subtracted", "errs"):
        np.testing.assert_allclose(
            products[name],
            expected[name],
            rtol=RELATIVE_TOLERANCE,
            atol=ABSOLUTE_TOLERANCE,
            equal_nan=True,
            err_msg=name,
        )


def test_the_golden_frame_exercises_the_sky_fit(golden: dict[str, np.ndarray]) -> None:
    # A GOLDEN FILE OF EMPTY PRODUCTS WOULD PASS ANY CODE: THE MODEL MUST HOLD THE SKY LINES AND THE ROWS MUST BE FITTED
    for arm in ARMS:
        model = golden[f"{arm}_model"]
        assert np.nanmax(model) > 10 * SKY_LEVEL
        assert np.nanmedian(model) == pytest.approx(SKY_LEVEL, rel=0.1)
        assert not golden[f"{arm}_mask"].all()


def test_the_golden_model_holds_every_sky_line_in_both_orders(golden: dict[str, np.ndarray]) -> None:
    # THE PRE-FIT CLIP CAN FLAG A WHOLE LINE CORE AND THE FIT THEN LOSES THE LINE (DY-2118): THE OLD 24-PIXEL FRAME DID
    mapTable = _map_table()
    tiltedColumn = mapTable["x"].to_numpy(dtype=float) + 0.2 * mapTable["slit_position"].to_numpy(dtype=float)
    trueSky = _true_sky(tiltedColumn)
    for arm in ARMS:
        model = golden[f"{arm}_model"][mapTable["y"].to_numpy(), mapTable["x"].to_numpy()]
        for order in (STAR_ORDER, SKY_ORDER):
            for centre, _ in SKY_LINES:
                isCore = (mapTable["order"].to_numpy() == order) & (np.abs(tiltedColumn - centre) < 1.0)
                held = model[isCore].sum() / trueSky[isCore].sum()
                assert 0.95 < held < 1.05, (
                    f"{arm} order {order} line at column {centre}: model over true sky {held:.3f}"
                )


def test_the_errs_of_both_arms_are_inflated_at_the_sky_lines(golden: dict[str, np.ndarray]) -> None:
    # THE FRAME REACHES THE DY-1973 INFLATION: THE ERRS OF BOTH ARMS RISE ABOVE THE INPUT ERROR (VIS SINCE DY-2436)
    mapTable = _map_table()
    inputError = _input_error(mapTable)
    for arm in ARMS:
        assert (golden[f"{arm}_errs"] > inputError * 1.01).any()
