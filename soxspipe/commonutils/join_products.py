#!/usr/bin/env python
"""
*Decide which Phase 3 products the arms of one join SOF give, and build them*

Two good arms give a joined product, one good arm a single-arm product, and no good arm no product. Two good arms
that fail to join give a single-arm product each (see ``build_products``). An arm drops out when it failed to load,
when it is ``UNCALIBRATED`` next to an ``ABSOLUTE`` arm, or when its keywords or spectrum cannot make a single-arm
product. The arm that is left still gives its product.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from soxspipe.commonutils.join_spectra import JOINED, NIR_ARM, NO_PRODUCT, VIS_ARM, JoinError, plan_join
from soxspipe.commonutils.joined_keywords import JoinedKeywordError, check_same_observation
from soxspipe.commonutils.phase3_product import build_joined_product, build_single_arm_product, phase3_product
from soxspipe.commonutils.phase3_spectrum import Phase3SpectrumError
from soxspipe.commonutils.spectrum_names import Phase3NameError

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from pandas import DataFrame

    from soxspipe.commonutils.join_inputs import loaded_arm
    from soxspipe.commonutils.join_settings import join_settings


# THE DATA ERRORS OF A SINGLE-ARM BUILD: THE KEYWORDS, THE ONE-ROW PROJECTION AND THE PRODUCT NAME
SINGLE_ARM_ERRORS = (JoinedKeywordError, Phase3SpectrumError, Phase3NameError)

# THE ERRORS OF THE JOIN STEP: THE JOIN, AND THE DATA ERRORS OF ITS KEYWORDS, PROJECTION AND NAME. OTHER VALUE ERRORS,
# SUCH AS ASTROPY UNIT ERRORS, ARE BUGS AND STOP THE RUN
JOIN_ERRORS = (JoinError, *SINGLE_ARM_ERRORS)


@dataclass(frozen=True)
class product_set:
    """*the products of one join SOF, and the arms that did not make one*

    **Key Arguments:**

    - ``products`` -- the ``phase3_product`` of each product, empty when no arm is good
    - ``failed`` -- the reason each failed arm failed, by arm name
    - ``warnings`` -- the warnings the recipe logs, as text
    """

    products: tuple[phase3_product, ...] = ()
    failed: dict[str, str] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()


def _single_arm_products(
    names: Sequence[str],
    good: Mapping[str, loaded_arm],
    mode: str,
    kw: Callable[[str], str],
    qcByArm: Mapping[str, DataFrame | None],
) -> tuple[list[phase3_product], dict[str, str]]:
    """*build the single-arm product of each arm, and name the arms whose spectrum or keywords cannot make one*"""
    products: list[phase3_product] = []
    failed: dict[str, str] = {}
    for name in names:
        try:
            products.append(build_single_arm_product(good[name], mode, kw, qcByArm.get(name)))
        except SINGLE_ARM_ERRORS as error:
            failed[name] = str(error)
    return products, failed


def _single_arm_set(
    names: Sequence[str],
    good: Mapping[str, loaded_arm],
    mode: str,
    kw: Callable[[str], str],
    qcByArm: Mapping[str, DataFrame | None],
    failed: Mapping[str, str],
    warnings: Sequence[str],
) -> product_set:
    """*the* ``product_set`` *of the single-arm products of the named arms, and the arms that cannot make one*"""
    products, singleFailures = _single_arm_products(names, good, mode, kw, qcByArm)
    return product_set(tuple(products), {**failed, **singleFailures}, tuple(warnings))


def build_products(
    arms: Sequence[loaded_arm],
    settings: join_settings,
    mode: str,
    kw: Callable[[str], str],
    qcByArm: Mapping[str, DataFrame | None] | None = None,
) -> product_set:
    """*build the Phase 3 products that the arms of one join SOF give*

    Two good arms that are of one observation are joined. If the join step raises a ``JoinError`` or one of the data
    errors of the single-arm build (``JOIN_ERRORS``: ``JoinedKeywordError``, ``Phase3SpectrumError`` or
    ``Phase3NameError``), the arms fall back to a single-arm product each, and a warning gives the join error. The
    causes include too few bins in the scale windows, a bad exposure time or wavelength, a missing column, arms that
    differ in ``SPECSYS``, a joined spectrum with no good bin for ``SNR``, and an ``ESO TPL START`` that is not a time.
    Each arm then goes through the single-arm build, which fails an arm on its own if the arm is not valid. Arms that
    differ in ``ESO OBS ID`` or ``ESO TPL START`` never fall back. Any other error, such as an astropy
    ``UnitConversionError``, stops the run, in the join step and in the single-arm build, and the writer and the 2D
    files keep their errors. The Phase 3 checker still judges each product, so the SOF passes only when every written
    product passes it.

    **Key Arguments:**

    - ``arms`` -- the ``loaded_arm`` of each arm in the SOF, good or failed
    - ``settings`` -- the ``join_settings``
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``)
    - ``qcByArm`` -- the QC table of each arm's SOF, by arm name, which gives an uncalibrated stare spectrum its
      ``BGFLUX``. Default *None*

    **Return:**

    - ``result`` -- the ``product_set``

    **Raises:**

    - ``JoinedKeywordError`` -- if two good arms are not of one observation (``arm`` is *None*)

    **Usage:**

    ```python
    result = build_products(arms, self.joinSettings, mode, self.kw)
    ```
    """
    qcByArm = qcByArm or {}
    failed = {arm.arm: arm.reason for arm in arms if arm.spectrum is None}
    good = {arm.arm: arm for arm in arms if arm.spectrum is not None}
    plan = plan_join(*(good[name].spectrum if name in good else None for name in (VIS_ARM, NIR_ARM)))
    for name in [name for name in good if name not in plan.arms]:
        failed[name] = plan.warnings[0]
        del good[name]
    if plan.kind == NO_PRODUCT:
        return product_set((), failed, plan.warnings)
    if plan.kind != JOINED:
        return _single_arm_set(plan.arms, good, mode, kw, qcByArm, failed, plan.warnings)
    check_same_observation(good[VIS_ARM].header, good[NIR_ARM].header)
    try:
        joined = build_joined_product(good[VIS_ARM], good[NIR_ARM], settings, mode, kw)
    except JOIN_ERRORS as error:
        warning = f"The {VIS_ARM} and {NIR_ARM} arms cannot be joined, so each arm gives a single-arm product. {error}"
        return _single_arm_set(plan.arms, good, mode, kw, qcByArm, failed, (*plan.warnings, warning))
    return product_set((joined,), failed, plan.warnings + joined.warnings)
