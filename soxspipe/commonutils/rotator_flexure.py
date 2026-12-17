"""Predict the rotator flexure of the SOXS spectrograph: the shift of the spectrum against its arc (``ESO ADA ABSROT``).

The detector moves with the derotator angle. Daytime arcs are taken with the rotator parked at 0 degrees, so a night
frame at another angle sits at a different place than its arc solution says (DY-2486). One harmonic in the angle
describes the shift of an order's lines, in detector px along the dispersion axis:

    F(theta) = c + a * cos(theta) + b * sin(theta)

The shift of a science frame against its calibration is science minus calibration, the same sign as the
``SKY SHIFT O<n> PX`` QC: positive when the features move to larger pixel coordinates. The coefficients live in the
``rotator-flexure-model`` block of the arm's detector parameters (X-Shooter has none, so nothing changes there).
"""

import math
from collections.abc import Iterable, Mapping, Sequence
from itertools import accumulate
from typing import Any, NamedTuple

import numpy as np
import pandas as pd

from soxspipe.commonutils.nir_sky_refit import order_geometry, order_sky_correction
from soxspipe.commonutils.ug_wavelength_transfer import (
    VIS_I_ORDER,
    detector_px_to_nm_shift,
    mid_exposure_rotator_angle,
)

MODEL_KEY = "rotator-flexure-model"
# THE YAML KEY OF A CURVE THAT SERVES EVERY ORDER OF THE ARM (NIR), AND THE KEY IT GETS IN THE LOADED MODELS
ALL_ORDERS_YAML_KEY = "all-orders"
ALL_ORDERS = "all"
CURVE_TERMS = ("c", "cos", "sin")
RMS_TERM = "rms_px"
# THE RECIPE SETTING THAT SWITCHES THE MODEL ON OR OFF
FLEXURE_SETTING = "apply-flexure-model"
PRED_QC_NAME = "SKY FLEX PRED PX"
RESID_QC_NAME = "SKY FLEX RESID PX"
PRED_QC_COMMENT = "Flexure shift predicted from ABSROT"
RESID_QC_COMMENT = "Sky-measured minus predicted shift"
QC_DECIMALS = 3
# THE COMMENT OF THE SKY SHIFT O<n> SRC CARD OF AN ORDER SHIFTED BY THE MODEL (AT MOST ABOUT 31 CHARACTERS)
FLEXURE_SHIFT_COMMENT = "flexure model at ABSROT"
# THE source OF THE order_sky_correction OF A NIR ORDER THAT THE GLOBAL SKY FIT LEFT OUT AND THE MODEL SHIFTED
SOURCE_FLEXURE = "flexure-model"
# A SKY-MEASURED SHIFT THIS FAR (px) FROM THE PREDICTION IS FLAGGED. THE NIR CURVE'S LEAVE-ONE-NIGHT-OUT RMS IS 0.70 px.
# THE VIS rms_px (0.45 FOR r, 0.56 FOR i) ARE THE RMS OF THE SKY SHIFT MINUS THE ARC PREDICTION ON 25 JUNE/JULY 2026
# FRAMES, NOT LEAVE-ONE-NIGHT-OUT. 2 px IS ABOUT 3 TIMES THESE AND POINTS TO A WRONG SKY-LINE LOCK, OR A FRAME OFF THE
# CURVE (DY-2486)
FLEXURE_RESIDUAL_WARNING_PX = 2.0


class flexure_coeffs(NamedTuple):
    """The curve ``c + cos * cos(theta) + sin * sin(theta)`` of one order (or one arm), in px, and the rms of the
    leave-one-night-out prediction ``rmsPx``, which is the uncertainty of a shift that the model predicts."""

    c: float
    cos: float
    sin: float
    rmsPx: float


def _read_curve(label: str, curve: Any) -> flexure_coeffs:
    """*the coefficients of one curve, or ``ValueError`` naming the curve if a term is missing or not usable*"""
    try:
        terms = [float(curve[term]) for term in (*CURVE_TERMS, RMS_TERM)]
    except (KeyError, TypeError, ValueError) as e:
        raise ValueError(
            f"the {MODEL_KEY} detector parameters need numeric {CURVE_TERMS} and {RMS_TERM} for {label} ({e})"
        ) from e
    if not all(math.isfinite(term) for term in terms):
        raise ValueError(f"the {MODEL_KEY} detector parameters hold a non-finite term for {label}")
    if terms[-1] <= 0:
        raise ValueError(f"the {MODEL_KEY} detector parameters need a positive {RMS_TERM} for {label}")
    return flexure_coeffs(*terms)


def load_flexure_models(detectorParams: Mapping[str, Any]) -> dict[int | str, flexure_coeffs] | None:
    """*read the flexure curves from the arm's detector parameters*

    **Key Arguments:**

    - ``detectorParams`` -- the arm's detector parameters (a block of ``soxs_detector_parameters.yaml``)

    **Return:**

    - ``models`` -- ``{order: flexure_coeffs}``, or ``{"all": flexure_coeffs}`` for an arm with one curve for every
      order, or *None* if the arm has no ``rotator-flexure-model`` block

    A block that is present but is not a mapping, has no curve, or holds a curve with a missing, non-numeric or
    non-finite term, or an ``rms_px`` that is not positive, raises ``ValueError``.

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import load_flexure_models
    models = load_flexure_models(self.detectorParams)
    ```
    """
    block = detectorParams.get(MODEL_KEY)
    if block is None:
        return None
    orders = block.get("orders") if isinstance(block, Mapping) else None
    if not isinstance(orders, Mapping) or not orders:
        raise ValueError(f"the {MODEL_KEY} detector parameters need an `orders` mapping with at least one curve")
    models = {}
    for key, curve in orders.items():
        if key == ALL_ORDERS_YAML_KEY:
            models[ALL_ORDERS] = _read_curve(key, curve)
        elif isinstance(key, int) and not isinstance(key, bool):
            models[key] = _read_curve(f"order {key}", curve)
        else:
            raise ValueError(
                f"the {MODEL_KEY} detector parameters name `{key}`, not an order or `{ALL_ORDERS_YAML_KEY}`"
            )
    return models


def model_for_order(models: Mapping[int | str, flexure_coeffs] | None, order: Any) -> flexure_coeffs | None:
    """*the curve that predicts an order's shift, or None if the order has no model*

    **Key Arguments:**

    - ``models`` -- the result of ``load_flexure_models``
    - ``order`` -- the order number

    **Return:**

    - ``coeffs`` -- the arm-wide curve if there is one, else the order's own curve, else *None*

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import model_for_order
    coeffs = model_for_order(models, order)
    ```
    """
    if models is None:
        return None
    if ALL_ORDERS in models:
        return models[ALL_ORDERS]
    try:
        return models.get(int(order))
    except (TypeError, ValueError):
        return None


def predict_px(coeffs: flexure_coeffs, thetaDeg: float) -> float:
    """*the flexure shift F(theta) in px at a rotator angle in degrees*

    **Key Arguments:**

    - ``coeffs`` -- the curve
    - ``thetaDeg`` -- the rotator angle in degrees

    **Return:**

    - ``shiftPx`` -- the shift in px

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import predict_px
    shiftPx = predict_px(coeffs, 56.5)
    ```
    """
    theta = math.radians(thetaDeg)
    return coeffs.c + coeffs.cos * math.cos(theta) + coeffs.sin * math.sin(theta)


def shift_against_calibration_px(coeffs: flexure_coeffs, scienceDeg: float, calibrationDeg: float | None) -> float:
    """*the shift of a science frame against its calibration, F(science) - F(calibration), in px*

    A calibration with no usable angle is a daytime arc. Its reference is 0, not F(0 degrees): the curve is measured
    against the daytime arcs, so F(0) is part of what the model predicts, and subtracting it would bias the shift.

    **Key Arguments:**

    - ``coeffs`` -- the curve
    - ``scienceDeg`` -- the science frame's rotator angle in degrees
    - ``calibrationDeg`` -- the calibration frame's rotator angle in degrees, or *None* for a daytime arc

    **Return:**

    - ``shiftPx`` -- the predicted shift in px

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import shift_against_calibration_px
    shiftPx = shift_against_calibration_px(coeffs, 56.5, None)
    ```
    """
    reference = 0.0 if calibrationDeg is None else predict_px(coeffs, calibrationDeg)
    return predict_px(coeffs, scienceDeg) - reference


def rotator_angle(header: Mapping[str, Any], kw: Any) -> float | None:
    """*the frame's rotator angle in degrees, or None if it has no usable ``ABSROT``*

    Every read of a rotator angle for the model, science or calibration, goes through this function. It is the angle
    halfway through the exposure (``mid_exposure_rotator_angle``; ruling of 2026-12-10), or the end angle when the
    start angle is missing.

    **Key Arguments:**

    - ``header`` -- the FITS header to read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``angle`` -- the angle in degrees, or *None* for a missing, non-numeric or placeholder angle

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import rotator_angle
    angle = rotator_angle(frame.header, self.kw)
    ```
    """
    return mid_exposure_rotator_angle(header, kw)


class sky_measurement(NamedTuple):
    """The shift (px) that the sky lines of one order gave, and the number of lines it rests on."""

    shiftPx: float
    nLines: int


class flexure_check(NamedTuple):
    """The model's prediction for a frame (px) and the sky-measured shift minus that prediction (px), or *None* for a
    frame with no sky-measured shift."""

    predictedPx: float
    residualPx: float | None


class order_shift(NamedTuple):
    """The shift the model predicts for one order: the detector motion (px), the wavelength shift that corrects it (nm),
    and its uncertainty, the rms of the curve times the dispersion (nm)."""

    shiftPx: float
    shiftNm: float
    errorNm: float


def flexure_switched_on(recipeSettings: Mapping[str, Any]) -> bool:
    """*whether the recipe setting ``apply-flexure-model`` switches the model on*

    A recipe settings file from before the key existed has none, and the model is on.

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe's settings

    **Return:**

    - ``switchedOn`` -- *True* unless the setting is ``False``

    **Raises:**

    - ``ValueError`` -- if the setting is neither ``True`` nor ``False``

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import flexure_switched_on
    switchedOn = flexure_switched_on(self.recipeSettings)
    ```
    """
    switchedOn = recipeSettings.get(FLEXURE_SETTING, True)
    if not isinstance(switchedOn, bool):
        raise ValueError(f"The `{FLEXURE_SETTING}` setting must be True or False, not {switchedOn!r}")
    return switchedOn


def weighted_median_px(samples: Iterable[sky_measurement]) -> float | None:
    """*the median shift of the orders, each counted as many times as it has sky lines*

    An order with no lines has no weight. When the lines split exactly in half, the median is the mean of the two
    shifts at the split.

    **Key Arguments:**

    - ``samples`` -- the ``sky_measurement`` of each sky-measured order

    **Return:**

    - ``medianPx`` -- the weighted median in px, or *None* if no order has a line

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import sky_measurement, weighted_median_px
    medianPx = weighted_median_px([sky_measurement(-1.5, 40), sky_measurement(-1.3, 10)])
    ```
    """
    kept = sorted((s for s in samples if s.nLines > 0), key=lambda s: s.shiftPx)
    if not kept:
        return None
    cumulative = list(accumulate(s.nLines for s in kept))
    half = cumulative[-1] / 2
    index = next(i for i, lines in enumerate(cumulative) if lines >= half)
    if cumulative[index] == half:
        return (kept[index].shiftPx + kept[index + 1].shiftPx) / 2
    return kept[index].shiftPx


def predict_frame_px(
    models: Mapping[int | str, flexure_coeffs],
    order: Any,
    scienceHeader: Mapping[str, Any],
    calibrationHeader: Mapping[str, Any] | None,
    kw: Any,
) -> tuple[float | None, str | None]:
    """*the shift (px) that the model predicts for an order of a science frame against its calibration frame*

    A daytime arc has no usable ``ABSROT`` and then the reference is 0 (``shift_against_calibration_px``). An arc whose
    header could not be read has an unknown angle, not a daytime one, so it gives no prediction.

    **Key Arguments:**

    - ``models`` -- the result of ``load_flexure_models``
    - ``order`` -- the order whose curve predicts the shift (NIR: any, the curve is arm-wide)
    - ``scienceHeader`` -- the header of the science frame
    - ``calibrationHeader`` -- the header of the arc the wavelength solution comes from, or *None* if it could not be
      read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``shiftPx`` -- the predicted shift, or *None* if it cannot be made
    - ``reason`` -- why there is no prediction, or *None* when there is one

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import predict_frame_px
    shiftPx, reason = predict_frame_px(models, 4, scienceHeader, arcHeader, self.kw)
    ```
    """
    coeffs = model_for_order(models, order)
    if coeffs is None:
        return None, f"the flexure model has no curve for order {order}"
    if calibrationHeader is None:
        return None, "the arc header could not be read, so the rotator angle of the arc is unknown"
    scienceDeg = rotator_angle(scienceHeader, kw)
    if scienceDeg is None:
        return None, "the science frame has no usable ABSROT"
    # NO PARK-ANGLE FALLBACK: THE CURVE IS MEASURED AGAINST A DAYTIME ARC, WHICH shift_against_calibration_px HANDLES
    return shift_against_calibration_px(coeffs, scienceDeg, rotator_angle(calibrationHeader, kw)), None


def predict_order_shifts(
    models: Mapping[int | str, flexure_coeffs],
    orders: Iterable[Any],
    dispersions: Mapping[Any, float],
    scienceHeader: Mapping[str, Any],
    calibrationHeader: Mapping[str, Any] | None,
    kw: Any,
) -> tuple[dict[Any, order_shift], str | None]:
    """*the shift to apply to each order that has a curve and a dispersion*

    **Key Arguments:**

    - ``models`` -- the result of ``load_flexure_models``
    - ``orders`` -- the orders to predict
    - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``
    - ``scienceHeader`` -- the header of the science frame
    - ``calibrationHeader`` -- the header of the arc the wavelength solution comes from, or *None* if it could not be
      read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``shifts`` -- ``{order: order_shift}``, without the orders that have no curve or no dispersion
    - ``reason`` -- why the last order left out has no shift, or *None* when every order has one

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import predict_order_shifts
    shifts, reason = predict_order_shifts(models, [1, 4], dispersions, scienceHeader, arcHeader, self.kw)
    ```
    """
    shifts = {}
    reason = None
    for order in orders:
        coeffs = model_for_order(models, order)
        if coeffs is None:
            continue
        if order not in dispersions:
            reason = f"order {order} has no dispersion"
            continue
        shiftPx, whyNot = predict_frame_px(models, order, scienceHeader, calibrationHeader, kw)
        if shiftPx is None:
            reason = whyNot
            continue
        dispersion = dispersions[order]
        shifts[order] = order_shift(
            shiftPx, detector_px_to_nm_shift(shiftPx, dispersion), coeffs.rmsPx * abs(dispersion)
        )
    return shifts, reason


def _finite_values(values: Iterable[float]) -> np.ndarray:
    """Return the finite numbers of a column, as floats."""
    numbers = pd.to_numeric(pd.Series(values), errors="coerce").to_numpy(dtype=float)
    return numbers[np.isfinite(numbers)]


def rigid_flexure_correction(
    order: int,
    shiftPx: float,
    wavelengthsNm: Iterable[float],
    dispersionNmPerPx: float,
    pixelScalesNm: Iterable[float],
) -> order_sky_correction:
    """*the predicted shift of a NIR order as a correction that the global sky fit's other users can apply*

    Every row of the order moves by the same detector shift. The median pixel scale is that of the order's usable rows
    (finite and above 0), so a row at the median moves by exactly the shift recorded as ``SKY SHIFT O<n>``. An order
    with no usable row takes the size of the dispersion.

    **Key Arguments:**

    - ``order`` -- the order
    - ``shiftPx`` -- the predicted detector shift (px)
    - ``wavelengthsNm`` -- the wavelengths (nm) of the order's rows
    - ``dispersionNmPerPx`` -- the order's signed dispersion (nm/px)
    - ``pixelScalesNm`` -- the ``pixelScaleNm`` of the same rows

    **Return:**

    - ``correction`` -- the ``order_sky_correction``

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import rigid_flexure_correction
    correction = rigid_flexure_correction(14, -1.08, orderDF["wavelengthMean"], -0.05, orderDF["pixelScaleNm"])
    ```
    """
    wavelengths = _finite_values(wavelengthsNm)
    scales = _finite_values(pixelScalesNm)
    scales = scales[scales > 0]
    # A RIGID SHIFT DOES NOT DEPEND ON THE CENTRE OR THE RANGE, BUT THE GEOMETRY NEEDS FINITE ONES
    low, high = (wavelengths.min(), wavelengths.max()) if wavelengths.size else (0.0, 0.0)
    geometry = order_geometry(
        centreNm=float((high + low) / 2),
        halfRangeNm=float((high - low) / 2) or 1.0,
        dispersionNmPerPx=float(dispersionNmPerPx),
        medianPixelScaleNm=float(np.median(scales)) if scales.size else abs(float(dispersionNmPerPx)),
    )
    return order_sky_correction(order, float(shiftPx), (0.0,), 0.0, 0, geometry, source=SOURCE_FLEXURE)


def evaluate_flexure(
    models: Mapping[int | str, flexure_coeffs],
    referenceOrder: Any,
    samples: Sequence[sky_measurement],
    scienceHeader: Mapping[str, Any],
    calibrationHeader: Mapping[str, Any] | None,
    kw: Any,
) -> tuple[flexure_check | None, str | None]:
    """*compare the sky-measured shift of a frame with the shift the flexure model predicts for its rotator angle*

    The measured shift is the line-count-weighted median of ``samples``. The prediction is that of ``predict_frame_px``.
    A frame with no sky-measured shift has a prediction and no residual.

    **Key Arguments:**

    - ``models`` -- the result of ``load_flexure_models``
    - ``referenceOrder`` -- the order whose curve predicts the shift (VIS: order i; NIR: any, the curve is arm-wide)
    - ``samples`` -- the sky-measured shift of each order
    - ``scienceHeader`` -- the header of the science frame
    - ``calibrationHeader`` -- the header of the arc the wavelength solution comes from, or *None* if it could not be
      read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``check`` -- the ``flexure_check``, or *None* if there is no prediction
    - ``reason`` -- why there is no check, or *None* when there is one

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import evaluate_flexure
    check, reason = evaluate_flexure(models, 4, samples, scienceHeader, arcHeader, self.kw)
    ```
    """
    predictedPx, reason = predict_frame_px(models, referenceOrder, scienceHeader, calibrationHeader, kw)
    if predictedPx is None:
        return None, reason
    measuredPx = weighted_median_px(samples)
    return flexure_check(predictedPx, None if measuredPx is None else measuredPx - predictedPx), None


def flexure_warning(check: flexure_check) -> str | None:
    """*the warning for a check whose residual is above ``FLEXURE_RESIDUAL_WARNING_PX``, or None*

    **Key Arguments:**

    - ``check`` -- the ``flexure_check`` of the frame

    **Return:**

    - ``message`` -- the warning text, or *None* if the residual is within the limit or there is none

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import flexure_warning
    message = flexure_warning(check)
    ```
    """
    if check.residualPx is None or abs(check.residualPx) <= FLEXURE_RESIDUAL_WARNING_PX:
        return None
    return (
        f"The sky-measured shift is {check.residualPx:+.2f} px from the {check.predictedPx:+.2f} px that the "
        f"rotator-flexure model predicts (limit {FLEXURE_RESIDUAL_WARNING_PX:0.1f} px)"
    )


def record_flexure_qcs(qcTable: Any, recipeName: str, dateObs: str, check: flexure_check) -> Any:
    """*write the ``SKY FLEX PRED PX`` and ``SKY FLEX RESID PX`` QCs to a QC table, replacing any earlier ones*

    A nod or offset recipe extracts more than once into the same table, so the rows of an earlier extraction are
    dropped first and the table holds one row of each. A check with no residual writes only ``SKY FLEX PRED PX``.

    **Key Arguments:**

    - ``qcTable`` -- the QC table (not changed)
    - ``recipeName`` -- the recipe name to record against the rows
    - ``dateObs`` -- the observation date (UTC) to record against the rows
    - ``check`` -- the ``flexure_check`` to record

    **Return:**

    - ``qcTable`` -- a new QC table with the rows of the check

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import record_flexure_qcs
    self.qc = record_flexure_qcs(self.qc, self.recipeName, self.dateObs, check)
    ```
    """
    from soxspipe.commonutils.toolkit import append_qc, utcnow_string

    qcTable = drop_flexure_qcs(qcTable)
    reductionDate = utcnow_string()
    rows = [
        (PRED_QC_NAME, check.predictedPx, PRED_QC_COMMENT),
        (RESID_QC_NAME, check.residualPx, RESID_QC_COMMENT),
    ]
    for name, value, comment in rows:
        if value is None:
            continue
        qcTable = append_qc(
            qcTable,
            recipeName=recipeName,
            qcName=name,
            qcValue=round(value, QC_DECIMALS),
            qcComment=comment,
            obsDateUtc=dateObs,
            reductionDateUtc=reductionDate,
            qcUnit="px",
            toHeader=True,
        )
    return qcTable


def drop_flexure_qcs(qcTable: Any) -> Any:
    """*the QC table without the ``SKY FLEX PRED PX`` and ``SKY FLEX RESID PX`` rows*

    A later extraction of a nod or offset recipe that cannot make a check calls this, so the table never keeps the
    cards of an earlier extraction.

    **Key Arguments:**

    - ``qcTable`` -- the QC table (not changed)

    **Return:**

    - ``qcTable`` -- a new QC table without the two rows; the table itself if it has no ``qc_name`` column

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import drop_flexure_qcs
    self.qc = drop_flexure_qcs(self.qc)
    ```
    """
    if "qc_name" not in qcTable.columns:
        return qcTable
    return qcTable.loc[~qcTable["qc_name"].isin((PRED_QC_NAME, RESID_QC_NAME))]


def flexure_reference_order(arm: str) -> int | None:
    """*the one order whose sky shift and curve the QCs use, or None if every order counts*

    The SOXS VIS arm is checked on order i, the order with the most sky lines. Any other arm has one curve for every
    order, so every order that has a sky-measured shift counts.

    **Key Arguments:**

    - ``arm`` -- the arm of the instrument

    **Return:**

    - ``order`` -- the VIS i order (4) for VIS, else *None*

    **Usage:**

    ```python
    from soxspipe.commonutils.rotator_flexure import flexure_reference_order
    referenceOrder = flexure_reference_order(arm)
    ```
    """
    return VIS_I_ORDER if arm.upper() == "VIS" else None
