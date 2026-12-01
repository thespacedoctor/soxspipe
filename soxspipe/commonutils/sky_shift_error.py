"""*the pure parts of the uncertainty of an order's sky shift (DY-2359, DY-2360)*

The ``SKY SHIFT O<n> ERR`` QC is the uncertainty (nm) of the wavelength shift that the skyline tuning applied to order
n. Its formula depends on where the shift came from (DY-2307):

- a shift measured from the sky lines of the order has the standard error of the median of the kept line offsets,
  ``scatter * sqrt(pi / 2) / sqrt(n)``;
- a shift predicted by a model has the model's rms in px, times the dispersion of the order. The model's rms for the
  VIS r order is in ``r-from-i-transfer``, and for the u and g orders in ``ug-wavelength-transfer``;
- a NIR order of the global fit with its own offset has the standard error of that offset (``nir_sky_refit``). Every
  other NIR order of the fit (the model alone, or its own measured shift) has the rms of the fit (``SKY FIT RMS PX``)
  times the dispersion, with no root of n (``nir_shift_error_for``). A velocity order with its own offset
  (``own-tilt-min-order``, DY-2502) adds the standard error of that offset in quadrature to the velocity-fit rms;
- an order that was not shifted has the fixed per-arm uncertainty of an untuned wavelength solution, in the
  ``sky-shift-uncertainty-nm`` block of the detector parameters.

The pieces that need the classification of a shift (``measured``, ``model`` or ``none``) live in the extraction, which
holds it. This module imports nothing from a recipe.

Author
: David Young

Date Created
: November 27, 2026
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from typing import Any, NamedTuple


# THE STANDARD ERROR OF THE MEDIAN OF A NORMAL SAMPLE IS THIS FACTOR TIMES THE STANDARD ERROR OF THE MEAN (1.2533)
MEDIAN_ERROR_FACTOR = math.sqrt(math.pi / 2)

# THE VALUES OF ``order_sky_correction.source`` IN nir_sky_refit: THE MODEL ALONE, THE MODEL PLUS THE ORDER'S OWN
# OFFSET, AND THE ORDER'S OWN MEASURED SHIFT. THEY LIVE HERE, IN THE LEAF MODULE, SO THAT nir_sky_refit AND THE ERROR
# FORMULA SHARE THEM WITHOUT IMPORTING EACH OTHER
SOURCE_GLOBAL = "global"
SOURCE_OWN_OFFSET = "own-offset"
SOURCE_OWN_SEED = "own-seed"

# THE NAME OF THE PER-ORDER QC, AND THE PATTERN THAT FINDS IT AGAIN: ONE SOURCE, SO A RENAME CANNOT DROP SPEC_SYE
SKY_SHIFT_ERROR_QC_PATTERN = re.compile(r"SKY SHIFT O\d+ ERR")

UNCERTAINTY_KEY = "sky-shift-uncertainty-nm"
# WHAT A NIR ORDER'S ERROR IS BASED ON (nir_shift_error_for): ITS OWN OFFSET, THE FIT RMS (POOLED, OR THE VELOCITY FIT'S
# ALONE, WITH OR WITHOUT THE STANDARD ERROR OF THE ORDER'S OWN OFFSET ON TOP, DY-2502), OR THE UNTUNED VALUE
NIR_OFFSET_BASIS = "offset"
NIR_FIT_BASIS = "fit"
NIR_VELOCITY_BASIS = "velocity"
NIR_VELOCITY_OFFSET_BASIS = "velocity-offset"
NIR_UNTUNED_BASIS = "untuned"

# THE TWO WAYS A SOLUTION CAN BE LEFT UNTUNED: TUNING SWITCHED OFF OR AN ORDER THAT FAILED (untuned), AND TUNING
# SKIPPED BECAUSE AN ARC IS ATTACHED TO THE SCIENCE FRAME (attached-arc, DY-1665)
UNTUNED_KEY = "untuned"
ATTACHED_ARC_KEY = "attached-arc"


def sky_shift_error_qc_name(order: Any) -> str:
    """*the name of the* ``SKY SHIFT O<n> ERR`` *QC of an order*

    **Key Arguments:**

    - ``order`` -- the echelle order, an int or an integer-valued numpy type

    **Return:**

    - ``name`` -- for example ``SKY SHIFT O4 ERR``, which ``SKY_SHIFT_ERROR_QC_PATTERN`` matches

    **Usage:**

    ```python
    from soxspipe.commonutils.sky_shift_error import sky_shift_error_qc_name
    name = sky_shift_error_qc_name(4)
    ```
    """
    return f"SKY SHIFT O{int(order)} ERR"


def median_standard_error_nm(scatterNm: float, nLines: int) -> float:
    """*the standard error of the median of the kept sky-line offsets of one order*

    **Key Arguments:**

    - ``scatterNm`` -- the standard deviation (nm) of the kept sky-line offsets
    - ``nLines`` -- the number of kept sky lines, at least 1

    **Return:**

    - ``errorNm`` -- ``scatterNm * sqrt(pi / 2) / sqrt(nLines)`` (nm)

    **Usage:**

    ```python
    from soxspipe.commonutils.sky_shift_error import median_standard_error_nm
    errorNm = median_standard_error_nm(stats["scatterNm"], stats["nLines"])
    ```
    """
    return MEDIAN_ERROR_FACTOR * scatterNm / math.sqrt(nLines)


def uncertainty_of_untuned_order_nm(detectorParams: Mapping[str, Any], kind: str) -> float | None:
    """*the fixed uncertainty (nm) of an order that the skyline tuning did not shift*

    **Key Arguments:**

    - ``detectorParams`` -- the arm's detector parameters
    - ``kind`` -- ``UNTUNED_KEY`` or ``ATTACHED_ARC_KEY``, the key of ``sky-shift-uncertainty-nm``

    **Return:**

    - ``errorNm`` -- the per-arm value (nm), or *None* if the arm has no value under ``kind``. An arm leaves a key out
      when its value was not measured

    **Raises:**

    - ``ValueError`` -- if the arm has a value that is not a finite positive number

    **Usage:**

    ```python
    from soxspipe.commonutils.sky_shift_error import UNTUNED_KEY, uncertainty_of_untuned_order_nm
    errorNm = uncertainty_of_untuned_order_nm(self.detectorParams, UNTUNED_KEY)
    ```
    """
    block = detectorParams.get(UNCERTAINTY_KEY) or {}
    if kind not in block:
        return None
    try:
        errorNm = float(block[kind])
    except (TypeError, ValueError) as e:
        raise ValueError(f"the {UNCERTAINTY_KEY} detector parameters need a numeric `{kind}` value ({e})") from e
    if not math.isfinite(errorNm) or errorNm <= 0:
        raise ValueError(f"the {UNCERTAINTY_KEY} detector parameters need a finite positive `{kind}` value")
    return errorNm


class nir_shift_error(NamedTuple):
    """The uncertainty (nm) of a NIR order's applied sky shift and the ``NIR_*_BASIS`` that gave it."""

    valueNm: float
    basis: str


def nir_shift_error_for(
    source: str | None,
    offsetErrorPx: float | None,
    dispersionNmPerPx: float | None,
    fitRmsPx: float | None,
    untunedNm: float | None,
    isVelocityRms: bool = False,
) -> nir_shift_error | None:
    """*the uncertainty of a NIR order's sky shift, by where the shift came from (DY-2307, DY-2360)*

    - ``SOURCE_OWN_OFFSET`` with an offset error: that standard error (px) times ``|dispersion|``
    - a velocity order with an offset error of its own (DY-2502): ``fitRmsPx`` and that error added in quadrature, times
      ``|dispersion|``
    - any other order of a global fit (``SOURCE_GLOBAL``, ``SOURCE_OWN_SEED``): ``fitRmsPx`` times ``|dispersion|``,
      with no root of n. An own-offset order with no offset error, which the fit never gives, takes this too
    - no shift (``source`` *None*), or no finite fit rms to use, as on the per-order fallback: ``untunedNm``

    **Key Arguments:**

    - ``source`` -- the ``order_sky_correction.source`` of the order, or *None* if no shift was applied
    - ``offsetErrorPx`` -- the standard error (px) of the order's own offset, or *None*
    - ``dispersionNmPerPx`` -- the signed dispersion (nm/px) of the order, or *None* if it has none
    - ``fitRmsPx`` -- ``SKY FIT RMS PX``, the rms (px) of the global fit, or *None* if no fit was used
    - ``untunedNm`` -- the arm's ``untuned`` value (nm), or *None* if it has none
    - ``isVelocityRms`` -- whether ``fitRmsPx`` is the scatter about the velocity fit alone (DY-2477), which gives the
      error ``NIR_VELOCITY_BASIS`` in place of ``NIR_FIT_BASIS``. With an ``offsetErrorPx`` it adds that error in
      quadrature and gives ``NIR_VELOCITY_OFFSET_BASIS``. Default *False*

    **Return:**

    - ``error`` -- the ``nir_shift_error``, or *None* if the order needs ``untunedNm`` and the arm has none

    **Usage:**

    ```python
    from soxspipe.commonutils.sky_shift_error import nir_shift_error_for
    error = nir_shift_error_for(
        correction.source, correction.offsetErrorPx, correction.geometry.dispersionNmPerPx, result.rmsPx, untunedNm
    )
    ```
    """
    if source is not None and dispersionNmPerPx is not None:
        scaleNm = abs(dispersionNmPerPx)
        if source == SOURCE_OWN_OFFSET and offsetErrorPx is not None:
            return nir_shift_error(offsetErrorPx * scaleNm, NIR_OFFSET_BASIS)
        if fitRmsPx is not None and math.isfinite(fitRmsPx):
            if isVelocityRms and offsetErrorPx is not None:
                return nir_shift_error(math.hypot(fitRmsPx, offsetErrorPx) * scaleNm, NIR_VELOCITY_OFFSET_BASIS)
            return nir_shift_error(fitRmsPx * scaleNm, NIR_VELOCITY_BASIS if isVelocityRms else NIR_FIT_BASIS)
    return None if untunedNm is None else nir_shift_error(untunedNm, NIR_UNTUNED_BASIS)
