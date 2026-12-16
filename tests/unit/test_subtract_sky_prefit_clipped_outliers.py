"""Testing the pixels the sky-fit clips flag, and which of them the sky-subtracted frame masks (DY-2622, DY-2738)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.nddata import CCDData

from soxspipe.commonutils import object_wing_model
from soxspipe.commonutils.object_wing_model import FAR_SLIT_ARCSEC
from soxspipe.commonutils.subtract_sky import subtract_sky
from tests.unit.test_subtract_sky_bspline_characterization import _subtractor as _fit_subtractor
from tests.unit.test_subtract_sky_restore_skyline_cores import (
    CONTINUUM,
    LINE_COLUMNS,
    OBJECT_CENTRE,
    OBJECT_WIDTH,
    RESTORE_KEY,
    SLIT_ROWS,
    _sky_order_with_object,
)

pytestmark = pytest.mark.unit

# THE SOXS DEFAULT FOR bspline_fitting_residual_clipping_sigma
CLIPPING_SIGMA = 10
COSMIC_RAY_COUNT = 30
COSMIC_RAY_EXCESS = 3000.0
# COSMIC RAYS ARE PUT THIS FAR FROM THE OBJECT CENTRE, OUTSIDE THE OBJECT GUARD OF FAR_SLIT_ARCSEC (DY-2651), AND AWAY
# FROM THE ORDER ENDS
COSMIC_RAY_MIN_OFFSET_ARCSEC = FAR_SLIT_ARCSEC + 0.5
END_MARGIN_COLUMNS = 50
CONTINUUM_LIMIT = CONTINUUM + 1.0
# THE BRIGHT OBJECT OF THE OBJECT-GUARD TESTS: ITS CORE AND WINGS STAND FAR ABOVE THE CLIP; ONLY THE GUARD SAVES THEM
BRIGHT_OBJECT_AMPLITUDE = 5000.0
WING_LOW_SIGMA, WING_HIGH_SIGMA = 1.5, 3.0
# A BROAD FAINT HALO AROUND THE OBJECT THAT LEAKS PAST THE OBJECT MASK, SO THE REAL OBJECT-WING REFIT CORRECTS THE ORDER
HALO_AMPLITUDE, HALO_WIDTH_ARCSEC = 40.0, 2.0
# THE WING OF THE RESIDUAL-CLIP TESTS: BELOW THE OBJECT, OUTSIDE ITS RANGE BUT WITHIN FAR_SLIT_ARCSEC OF ITS CENTRE
WING_COUNT = 30
WING_OFFSETS_ARCSEC = (1.5, FAR_SLIT_ARCSEC - 0.5)
OBJECT_RANGE = ((OBJECT_CENTRE - 1.0, OBJECT_CENTRE + 1.0),)


def _pipeline_subtractor(log: Any, wingCorrection: bool = False) -> subtract_sky:
    """A NIR subtractor with the settings of the real pre-fit clip, object masking and sky fit."""
    subtractor = _fit_subtractor(log, arm="NIR", iterationLimit=25, noiseSigma=5)
    subtractor.ndit = 1
    subtractor.settings = {"instrument": "soxs"}
    subtractor.axisA = "x"
    subtractor.axisB = "y"
    subtractor.detectorParams = {"dispersion-axis": "x"}
    subtractor.objectFrame = _frame()
    subtractor.recipeSettings["sky-subtraction"].update(
        {
            "bspline_fitting_residual_clipping_sigma": CLIPPING_SIGMA,
            "percentile_clipping_sigma": 3,
            "percentile_clipping_iterations": 15,
            "percentile_rolling_window_size": 35,
            "noise_rolling_window_size": 250,
            "min_points_per_knot": 15,
            "residual_floor_percentile": 80,
            RESTORE_KEY: True,
            "object_wing_correction": wingCorrection,
            "host_line_mask": False,
        }
    )
    return subtractor


def _frame() -> CCDData:
    """An empty frame the size of the synthetic order, the placeholder for the sky model and sky-subtracted frames."""
    return CCDData(np.zeros((SLIT_ROWS, LINE_COLUMNS)), unit="electron", mask=np.zeros((SLIT_ROWS, LINE_COLUMNS), bool))


def _order_with_cosmic_rays(objectAmplitude: float | None = None, seed: int = 1) -> tuple[pd.DataFrame, np.ndarray]:
    """The synthetic NIR order with its detector pixels, and single-pixel cosmic rays well off the object."""
    kwargs = {} if objectAmplitude is None else {"objectAmplitude": objectAmplitude}
    order, _ = _sky_order_with_object(seed=seed, **kwargs)
    order["x"] = np.repeat(np.arange(LINE_COLUMNS), SLIT_ROWS)
    order["y"] = np.tile(np.arange(SLIT_ROWS), LINE_COLUMNS)
    rng = np.random.default_rng(seed + 100)
    # ON THE CONTINUUM: A RAY ON A SKYLINE CORE IS RELEASED TO THE FIT AND LEFT TO THE RESIDUAL CLIP (DY-1972)
    isEligible = (
        (np.abs(order["slit_position"] - OBJECT_CENTRE) > COSMIC_RAY_MIN_OFFSET_ARCSEC)
        & (order["truth"] < CONTINUUM_LIMIT)
        & (order["x"] > END_MARGIN_COLUMNS)
        & (order["x"] < LINE_COLUMNS - END_MARGIN_COLUMNS)
    )
    rays = rng.choice(np.flatnonzero(isEligible.to_numpy()), size=COSMIC_RAY_COUNT, replace=False)
    order.loc[rays, "flux"] += COSMIC_RAY_EXCESS
    return order, rays


def _order_with_halo_and_cosmic_rays() -> tuple[pd.DataFrame, np.ndarray]:
    """The cosmic-ray order with a broad faint halo around the object, whose light leaks into the first sky fit."""
    order, rays = _order_with_cosmic_rays()
    order["flux"] += HALO_AMPLITUDE * np.exp(-0.5 * ((order["slit_position"] - OBJECT_CENTRE) / HALO_WIDTH_ARCSEC) ** 2)
    return order, rays


def _reduce(
    log: Any,
    order: pd.DataFrame,
    wingCorrection: bool = False,
    objectSlitRanges: tuple[tuple[float, float], ...] | None = None,
    releasedToFit: np.ndarray | None = None,
) -> tuple[pd.DataFrame, Any, Any]:
    """Clip, mask the object, fit the sky and write the order to the sky model and sky-subtracted frames.

    ``objectSlitRanges`` replaces the ranges the object search found, as if another order had set them.
    The pre-fit clip's flags are removed from the ``releasedToFit`` rows, so the residual clip judges them.
    """
    subtractor = _pipeline_subtractor(log, wingCorrection)
    clipped = subtractor.get_over_sampled_sky_from_order(order.copy())
    masked = subtractor.clip_object_slit_positions([clipped], aggressive=True)
    if objectSlitRanges is not None:
        subtractor.objectSlitRanges = objectSlitRanges
    if releasedToFit is not None:
        masked[0].loc[releasedToFit, ["flagged_object_clipped", "flagged_all_clipped"]] = False
    fitted, _, _ = subtractor._fit_sky_to_orders(masked)
    model, subtracted, residuals = subtractor.create_placeholder_images()
    model, subtracted, residuals = subtractor.add_data_to_placeholder_images(fitted[0], model, subtracted, residuals)
    return fitted[0], model, subtracted


def test_a_cosmic_ray_removed_by_the_pre_fit_clip_off_the_object_is_masked_in_skysub(log: Any) -> None:
    # ARRANGE
    order, rays = _order_with_cosmic_rays()

    # ACT
    fitted, _, subtracted = _reduce(log, order)

    # ASSERT
    rayRows = fitted.loc[rays]
    # THE PRE-FIT CLIP TOOK THE RAYS, SO THE RESIDUAL CLIP NEVER SAW THEM
    assert rayRows["flagged_object_clipped"].all()
    assert not rayRows["flagged_bspline_clipped"].any()
    assert subtracted.mask[rayRows["y"].to_numpy(), rayRows["x"].to_numpy()].all()


@pytest.mark.parametrize("wingCorrection", [False, True])
def test_object_trace_and_wing_pixels_removed_by_the_pre_fit_clip_stay_unmasked(log: Any, wingCorrection: bool) -> None:
    # ARRANGE
    order, _ = _order_with_cosmic_rays(objectAmplitude=BRIGHT_OBJECT_AMPLITUDE)

    # ACT
    fitted, _, subtracted = _reduce(log, order, wingCorrection)

    # ASSERT
    offset = (fitted["slit_position"] - OBJECT_CENTRE).abs()
    isPrefitClipped = fitted["flagged_object_clipped"] & ~fitted["flagged_bad_pixel_clipped"]
    isCore = isPrefitClipped & (offset < WING_LOW_SIGMA * OBJECT_WIDTH)
    isWing = isPrefitClipped & offset.between(WING_LOW_SIGMA * OBJECT_WIDTH, WING_HIGH_SIGMA * OBJECT_WIDTH)
    # THE BRIGHT CORE AND WINGS ARE FAR ABOVE THE SKY MODEL: WITHOUT THE OBJECT GUARD THEY WOULD BE MASKED
    assert (fitted.loc[isCore, "flux"] - fitted.loc[isCore, "sky_model"]).min() > COSMIC_RAY_EXCESS / 10
    assert isWing.sum() > 0
    for rows in (fitted.loc[isCore], fitted.loc[isWing]):
        assert not subtracted.mask[rows["y"].to_numpy(), rows["x"].to_numpy()].any()


@pytest.mark.parametrize("wingCorrection", [False, True])
def test_object_pixels_outside_a_range_set_by_other_orders_stay_unmasked(log: Any, wingCorrection: bool) -> None:
    """The object ranges come from all orders together, and the object moves along the slit from order to order.

    Here the range covers only the upper half of this order's bright object, as for VIS order r of CD-32 5613
    (DY-2651). The core below the range and its wings stay unmasked; the rays far from the object are still masked.
    """
    # ARRANGE
    order, rays = _order_with_cosmic_rays(objectAmplitude=BRIGHT_OBJECT_AMPLITUDE)
    rangeOffByOneOrder = ((OBJECT_CENTRE, OBJECT_CENTRE + 2.5),)

    # ACT
    fitted, _, subtracted = _reduce(log, order, wingCorrection, objectSlitRanges=rangeOffByOneOrder)

    # ASSERT
    offset = (fitted["slit_position"] - OBJECT_CENTRE).abs()
    isPrefitClipped = fitted["flagged_object_clipped"] & ~fitted["flagged_bad_pixel_clipped"]
    isObjectBelowRange = (
        isPrefitClipped & (fitted["slit_position"] < OBJECT_CENTRE) & (offset < WING_HIGH_SIGMA * OBJECT_WIDTH)
    )
    assert isObjectBelowRange.sum() > 0
    assert (fitted.loc[isObjectBelowRange, "flux"] - fitted.loc[isObjectBelowRange, "sky_model"]).max() > (
        COSMIC_RAY_EXCESS / 10
    )
    rows = fitted.loc[isObjectBelowRange]
    assert not subtracted.mask[rows["y"].to_numpy(), rows["x"].to_numpy()].any()
    rayRows = fitted.loc[rays]
    assert rayRows["flagged_prefit_clipped_high"].all()
    assert subtracted.mask[rayRows["y"].to_numpy(), rayRows["x"].to_numpy()].all()


def test_pixels_removed_by_the_pre_fit_clip_near_the_sky_model_stay_unmasked(log: Any) -> None:
    """Pre-fit-clipped pixels outside the object range that sit close to the model (noise tail, line flanks)."""
    # ARRANGE
    order, rays = _order_with_cosmic_rays()

    # ACT
    fitted, _, subtracted = _reduce(log, order)

    # ASSERT
    isRay = pd.Series(False, index=fitted.index)
    isRay.loc[rays] = True
    isOthers = fitted["flagged_object_clipped"] & ~fitted["flagged_bad_pixel_clipped"] & ~isRay
    isOthers &= (fitted["slit_position"] - OBJECT_CENTRE).abs() > COSMIC_RAY_MIN_OFFSET_ARCSEC
    assert isOthers.sum() > COSMIC_RAY_COUNT
    rows = fitted.loc[isOthers]
    assert not subtracted.mask[rows["y"].to_numpy(), rows["x"].to_numpy()].any()


@pytest.mark.parametrize("wingCorrection", [False, True])
def test_the_new_step_leaves_the_sky_model_and_sky_subtracted_flux_byte_identical(
    log: Any, monkeypatch: pytest.MonkeyPatch, wingCorrection: bool
) -> None:
    # ARRANGE
    order, _ = _order_with_cosmic_rays()
    fitted, model, subtracted = _reduce(log, order, wingCorrection)

    # ACT
    monkeypatch.setattr(subtract_sky, "_flag_prefit_clipped_outliers", lambda *_: None)
    fittedWithout, modelWithout, subtractedWithout = _reduce(log, order, wingCorrection)

    # ASSERT
    assert fitted["flagged_prefit_clipped_high"].any()
    assert np.array_equal(model.data, modelWithout.data, equal_nan=True)
    assert np.array_equal(subtracted.data, subtractedWithout.data, equal_nan=True)
    assert np.array_equal(fitted["sky_model"].to_numpy(), fittedWithout["sky_model"].to_numpy(), equal_nan=True)
    assert fitted["flagged_all_clipped"].equals(fittedWithout["flagged_all_clipped"])
    assert (subtracted.mask >= subtractedWithout.mask).all()


def test_the_flags_survive_a_real_object_wing_refit(log: Any) -> None:
    """The halo makes the real refit correct the order; the rays it leaves pre-fit-clipped are still masked."""
    # ARRANGE
    order, rays = _order_with_halo_and_cosmic_rays()

    # ACT
    firstFit, _, _ = _reduce(log, order, wingCorrection=False)
    refitted, _, subtracted = _reduce(log, order, wingCorrection=True)

    # ASSERT
    # THE REFIT RAN AND CHANGED THE SKY MODEL; ITS WING MODEL (ZERO POINT FAR FROM THE OBJECT) IS NONZERO AT THE RAYS
    assert refitted["object_wing_model"].max() > 0
    assert (refitted.loc[rays, "object_wing_model"] != 0).all()
    assert not np.allclose(refitted.sort_index()["sky_model"], firstFit.sort_index()["sky_model"])
    rayRows = refitted.loc[rays]
    assert rayRows["flagged_object_clipped"].all()
    assert rayRows["flagged_prefit_clipped_high"].all()
    assert subtracted.mask[rayRows["y"].to_numpy(), rayRows["x"].to_numpy()].all()


def test_the_flag_tests_the_flux_minus_the_object_wing_model(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """A wing model as large as a ray's excess explains it, so that ray is not flagged; the others still are."""
    # ARRANGE
    order, rays = _order_with_cosmic_rays()
    explained = rays[::2]
    wings = pd.Series(0.0, index=order.index)
    wings.loc[explained] = COSMIC_RAY_EXCESS

    def refit(self: subtract_sky, preFitOrder: pd.DataFrame, fitResult: tuple, *_: object) -> tuple:
        # AS THE REAL REFIT DOES: FIT THE FLUX MINUS THE WING MODEL, THEN PUT THE REAL FLUX BACK BESIDE THE WING MODEL
        refitInput = preFitOrder.copy()
        refitInput["flux"] = preFitOrder["flux"] - wings.reindex(preFitOrder.index)
        refitOrder, *rest = self.fit_bspline_curve_to_sky(refitInput)
        refitOrder["flux"] = preFitOrder["flux"].reindex(refitOrder.index)
        refitOrder["object_wing_model"] = wings.reindex(refitOrder.index)
        return (refitOrder, *rest)

    monkeypatch.setattr(subtract_sky, "_refit_without_object_wings", refit)

    # ACT
    fitted, _, _ = _reduce(log, order, wingCorrection=True)

    # ASSERT
    assert fitted.loc[rays, "flagged_object_clipped"].all()
    assert not fitted.loc[explained, "flagged_prefit_clipped_high"].any()
    assert fitted.loc[np.setdiff1d(rays, explained), "flagged_prefit_clipped_high"].all()


def test_nothing_is_tested_without_aggressive_object_masking(log: Any) -> None:
    """With no aggressive masking there are no object ranges, so no pre-fit-clipped pixel is tested."""
    # ARRANGE
    order, _ = _order_with_cosmic_rays()
    subtractor = _pipeline_subtractor(log)
    clipped = subtractor.get_over_sampled_sky_from_order(order.copy())
    masked = subtractor.clip_object_slit_positions([clipped], aggressive=False)

    # ACT
    fitted, _, _ = subtractor._fit_sky_to_orders(masked)

    # ASSERT
    assert subtractor.objectSlitRanges == ()
    assert not fitted[0]["flagged_prefit_clipped_high"].any()


def test_nothing_is_tested_when_aggressive_masking_finds_no_object_range(log: Any) -> None:
    """An undetected faint object may sit anywhere, so with no object range nothing is tested.

    Dave ruled this on 2026-12-04 (DY-2622): the rays here go unmasked rather than risk masking a faint object.
    """
    # ARRANGE
    order, rays = _order_with_cosmic_rays(objectAmplitude=0.0)
    subtractor = _pipeline_subtractor(log)
    clipped = subtractor.get_over_sampled_sky_from_order(order.copy())
    masked = subtractor.clip_object_slit_positions([clipped], aggressive=True)

    # ACT
    fitted, _, _ = subtractor._fit_sky_to_orders(masked)

    # ASSERT
    assert subtractor.objectSlitRanges == ()
    assert fitted[0].loc[rays, "flagged_object_clipped"].all()
    assert not fitted[0]["flagged_prefit_clipped_high"].any()


def test_nothing_is_tested_when_the_order_has_no_object_centre(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """With no centre for the order's own object, the object may sit anywhere in it, so nothing is tested (DY-2651)."""
    # ARRANGE
    order, rays = _order_with_cosmic_rays()
    monkeypatch.setattr(object_wing_model, "profile_peak", lambda *_: float("nan"))

    # ACT
    fitted, _, _ = _reduce(log, order)

    # ASSERT
    assert fitted.loc[rays, "flagged_object_clipped"].all()
    assert not fitted["flagged_prefit_clipped_high"].any()


def _order_with_wing_and_cosmic_rays() -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """The bright-object order with wing pixels outside ``OBJECT_RANGE``, and cosmic rays far from the object."""
    order, rays = _order_with_cosmic_rays(objectAmplitude=BRIGHT_OBJECT_AMPLITUDE)
    isWingPosition = (
        (OBJECT_CENTRE - order["slit_position"]).between(*WING_OFFSETS_ARCSEC)
        & (order["truth"] < CONTINUUM_LIMIT)
        & order["x"].between(END_MARGIN_COLUMNS, LINE_COLUMNS - END_MARGIN_COLUMNS)
    )
    wing = np.random.default_rng(7).choice(np.flatnonzero(isWingPosition.to_numpy()), size=WING_COUNT, replace=False)
    order.loc[wing, "flux"] += COSMIC_RAY_EXCESS
    return order, wing, rays


@pytest.mark.parametrize("wingCorrection", [False, True])
def test_a_wing_the_residual_clip_flags_near_the_orders_own_object_stays_unmasked(
    log: Any, wingCorrection: bool
) -> None:
    """The star's wing lies outside the object range of all orders, as in VIS order 3 of a SLIT1.5 standard (DY-2738).

    The residual clip flags the wing and the far rays alike as too high. Only the rays are masked.
    """
    # ARRANGE
    order, wing, rays = _order_with_wing_and_cosmic_rays()

    # ACT
    fitted, _, subtracted = _reduce(
        log, order, wingCorrection, objectSlitRanges=OBJECT_RANGE, releasedToFit=np.concatenate([wing, rays])
    )

    # ASSERT
    wingRows, rayRows = fitted.loc[wing], fitted.loc[rays]
    for rows in (wingRows, rayRows):
        assert (rows["flagged_bspline_clipped"] & rows["flagged_bspline_clipped_high"]).all()
    assert not subtracted.mask[wingRows["y"].to_numpy(), wingRows["x"].to_numpy()].any()
    assert subtracted.mask[rayRows["y"].to_numpy(), rayRows["x"].to_numpy()].all()


def test_every_high_clipped_pixel_is_masked_when_no_profile_bin_has_enough_pixels(log: Any) -> None:
    """The centre is then NaN, so no pixel is protected, the wing pixels near the object included (DY-2738)."""
    # ARRANGE
    order, wing, rays = _order_with_wing_and_cosmic_rays()
    released = np.concatenate([wing, rays])
    fitted, _, _ = _reduce(log, order, objectSlitRanges=OBJECT_RANGE, releasedToFit=released)
    subtractor = _pipeline_subtractor(log)

    # ACT
    _, subtracted, _ = subtractor.add_data_to_placeholder_images(
        fitted.assign(flagged_edge_clipped=True), *subtractor.create_placeholder_images()
    )

    # ASSERT
    rows = fitted.loc[released]
    assert (rows["flagged_bspline_clipped"] & rows["flagged_bspline_clipped_high"]).all()
    assert subtracted.mask[rows["y"].to_numpy(), rows["x"].to_numpy()].all()


def test_an_order_with_no_object_is_protected_around_its_noise_peak(log: Any) -> None:
    """The centre is the brightest profile bin, with no test that it is an object, as in DY-2651 (DY-2738)."""
    # ARRANGE
    order, _ = _order_with_cosmic_rays(objectAmplitude=0.0)
    isEligible = (order["truth"] < CONTINUUM_LIMIT) & order["x"].between(
        END_MARGIN_COLUMNS, LINE_COLUMNS - END_MARGIN_COLUMNS
    )
    everywhere = np.random.default_rng(11).choice(
        np.flatnonzero(isEligible.to_numpy()), size=4 * COSMIC_RAY_COUNT, replace=False
    )
    order.loc[everywhere, "flux"] += COSMIC_RAY_EXCESS

    # ACT
    fitted, _, subtracted = _reduce(log, order, objectSlitRanges=(), releasedToFit=everywhere)

    # ASSERT
    rows = fitted.loc[everywhere]
    rows = rows[rows["flagged_bspline_clipped"] & rows["flagged_bspline_clipped_high"]]
    isGood = ~fitted["flagged_edge_clipped"] & ~fitted["flagged_bad_pixel_clipped"]
    aboveSky = (fitted["flux"] - fitted["sky_model"])[isGood]
    noisePeak = object_wing_model.profile_peak(fitted.loc[isGood, "slit_position"].to_numpy(), aboveSky.to_numpy())
    isNear = (rows["slit_position"] - noisePeak).abs() <= FAR_SLIT_ARCSEC
    isMasked = subtracted.mask[rows["y"].to_numpy(), rows["x"].to_numpy()]
    assert isNear.sum() >= COSMIC_RAY_COUNT / 2
    assert (~isNear).sum() >= COSMIC_RAY_COUNT / 2
    assert np.array_equal(isMasked, ~isNear.to_numpy())
