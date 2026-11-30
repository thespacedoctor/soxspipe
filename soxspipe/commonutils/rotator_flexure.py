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
from typing import Any, NamedTuple

from soxspipe.commonutils.ug_wavelength_transfer import usable_rotator_angle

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
# A SKY-MEASURED SHIFT THIS FAR (px) FROM THE PREDICTION IS FLAGGED. THE MODEL'S LEAVE-ONE-NIGHT-OUT RMS IS 0.45 TO
# 0.70 px, SO 2 px IS ABOUT 3 TIMES THAT AND POINTS TO A WRONG SKY-LINE LOCK, OR A FRAME OFF THE CURVE (DY-2486)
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
    """*the flexure shift F(theta) in px at a rotator angle in degrees*"""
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
    """
    reference = 0.0 if calibrationDeg is None else predict_px(coeffs, calibrationDeg)
    return predict_px(coeffs, scienceDeg) - reference


def science_rotator_angle(header: Mapping[str, Any], kw: Any) -> float | None:
    """*the frame's rotator angle in degrees, or None if it has no usable ``ABSROT``*

    Every read of the angle for the model goes through this function, so a ruling on which point of the exposure to
    use (start, middle or end) changes one place. ``ABSROT`` is the end of the exposure for now.

    **Key Arguments:**

    - ``header`` -- the FITS header to read
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``angle`` -- the angle in degrees, or *None* for a missing, non-numeric or placeholder angle
    """
    return usable_rotator_angle(header, kw)


class sky_measurement(NamedTuple):
    """The shift (px) that the sky lines of one order gave, and the number of lines it rests on."""

    shiftPx: float
    nLines: int


class flexure_check(NamedTuple):
    """The model's prediction for a frame (px) and the sky-measured shift minus that prediction (px)."""

    predictedPx: float
    residualPx: float


def flexure_switched_on(recipeSettings: Mapping[str, Any]) -> bool:
    """*whether the recipe setting ``apply-flexure-model`` switches the model on*

    A recipe settings file from before the key existed has none, and the model is on.

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe's settings

    **Return:**

    - ``switchedOn`` -- *True* unless the setting is ``False``

    **Raises:**

    - ``ValueError`` -- if the setting is neither ``True`` nor ``False``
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
    """
    kept = sorted((s for s in samples if s.nLines > 0), key=lambda s: s.shiftPx)
    if not kept:
        return None
    half = sum(s.nLines for s in kept) / 2
    cumulative = 0
    for index, sample in enumerate(kept):
        cumulative += sample.nLines
        if cumulative > half:
            return sample.shiftPx
        if cumulative == half:
            return (sample.shiftPx + kept[index + 1].shiftPx) / 2
    return None


def evaluate_flexure(
    models: Mapping[int | str, flexure_coeffs],
    referenceOrder: Any,
    samples: Sequence[sky_measurement],
    scienceHeader: Mapping[str, Any],
    calibrationHeader: Mapping[str, Any],
    kw: Any,
) -> tuple[flexure_check | None, str | None]:
    """*compare the sky-measured shift of a frame with the shift the flexure model predicts for its rotator angle*

    The measured shift is the line-count-weighted median of ``samples``. The prediction is the curve of
    ``referenceOrder`` against the calibration frame. The calibration is the dispersion map's arc: a daytime arc has no
    usable ``ABSROT`` and then the reference is 0 (``shift_against_calibration_px``).

    **Key Arguments:**

    - ``models`` -- the result of ``load_flexure_models``
    - ``referenceOrder`` -- the order whose curve predicts the shift (VIS: order i; NIR: any, the curve is arm-wide)
    - ``samples`` -- the sky-measured shift of each order
    - ``scienceHeader`` -- the header of the science frame
    - ``calibrationHeader`` -- the header of the arc the wavelength solution comes from
    - ``kw`` -- the keyword lookup, mapping an alias such as ``ABSROT`` to the header keyword

    **Return:**

    - ``check`` -- the ``flexure_check``, or *None* if it cannot be made
    - ``reason`` -- why there is no check, or *None* when there is one
    """
    coeffs = model_for_order(models, referenceOrder)
    if coeffs is None:
        return None, f"the flexure model has no curve for order {referenceOrder}"
    scienceDeg = science_rotator_angle(scienceHeader, kw)
    if scienceDeg is None:
        return None, "the science frame has no usable ABSROT"
    measuredPx = weighted_median_px(samples)
    if measuredPx is None:
        return None, "no order has a sky-measured shift"
    # NO PARK-ANGLE FALLBACK: THE CURVE IS MEASURED AGAINST A DAYTIME ARC, WHICH shift_against_calibration_px HANDLES
    calibrationDeg = usable_rotator_angle(calibrationHeader, kw)
    predictedPx = shift_against_calibration_px(coeffs, scienceDeg, calibrationDeg)
    return flexure_check(predictedPx, measuredPx - predictedPx), None


def flexure_warning(check: flexure_check) -> str | None:
    """*the warning for a check whose residual is above ``FLEXURE_RESIDUAL_WARNING_PX``, or None*"""
    if abs(check.residualPx) <= FLEXURE_RESIDUAL_WARNING_PX:
        return None
    return (
        f"The sky-measured shift is {check.residualPx:+.2f} px from the {check.predictedPx:+.2f} px that the "
        f"rotator-flexure model predicts (limit {FLEXURE_RESIDUAL_WARNING_PX:0.1f} px)"
    )


def record_flexure_qcs(qcTable: Any, recipeName: str, dateObs: str, check: flexure_check) -> Any:
    """*write the ``SKY FLEX PRED PX`` and ``SKY FLEX RESID PX`` QCs to a QC table, replacing any earlier ones*

    A nod or offset recipe extracts more than once into the same table, so the rows of an earlier extraction are
    dropped first and the table holds one row of each.

    **Key Arguments:**

    - ``qcTable`` -- the QC table (not changed)
    - ``recipeName`` -- the recipe name to record against the rows
    - ``dateObs`` -- the observation date (UTC) to record against the rows
    - ``check`` -- the ``flexure_check`` to record

    **Return:**

    - ``qcTable`` -- a new QC table with the two rows
    """
    from soxspipe.commonutils.toolkit import append_qc, utcnow_string

    names = (PRED_QC_NAME, RESID_QC_NAME)
    if "qc_name" in qcTable.columns:
        qcTable = qcTable.loc[~qcTable["qc_name"].isin(names)]
    reductionDate = utcnow_string()
    rows = [
        (PRED_QC_NAME, check.predictedPx, PRED_QC_COMMENT),
        (RESID_QC_NAME, check.residualPx, RESID_QC_COMMENT),
    ]
    for name, value, comment in rows:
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
