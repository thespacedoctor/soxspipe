#!/usr/bin/env python
"""
*Decide which Phase 3 products the arms of one join SOF give, and build them*

Two good arms give a joined product, one good arm a single-arm product, and no good arm no product. Two good arms
whose data cannot support a join (``JoinDataError``) fall back to a single-arm product each. An arm drops out
when it failed to load, when it is ``UNCALIBRATED`` next to an ``ABSOLUTE`` arm, or when its keywords or spectrum
cannot make a product. The plan is made again without the arm that dropped out, so the arm that is left still gives a
product.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from soxspipe.commonutils.join_spectra import JOINED, NIR_ARM, NO_PRODUCT, VIS_ARM, JoinDataError, plan_join
from soxspipe.commonutils.joined_keywords import JoinedKeywordError, check_same_observation
from soxspipe.commonutils.phase3_product import build_joined_product, build_single_arm_product, phase3_product

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from pandas import DataFrame

    from soxspipe.commonutils.join_inputs import loaded_arm
    from soxspipe.commonutils.join_settings import join_settings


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
        except (JoinedKeywordError, ValueError) as error:
            failed[name] = str(error)
    return products, failed


def _fallback_warning(error: JoinDataError) -> str:
    """*the warning that says why two good arms give single-arm products and no joined product*"""
    return f"The {VIS_ARM} and {NIR_ARM} arms cannot be joined, so each arm gives a single-arm product. {error}"


def build_products(
    arms: Sequence[loaded_arm],
    settings: join_settings,
    mode: str,
    kw: Callable[[str], str],
    qcByArm: Mapping[str, DataFrame | None] | None = None,
) -> product_set:
    """*build the Phase 3 products that the arms of one join SOF give*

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

    - ``JoinError`` -- if two good arms are malformed for a join (a missing column, a bad exposure time or wavelength).
      Two good arms whose data cannot support a join (``JoinDataError``) give a single-arm product each, and a warning
      that gives the error
    - ``JoinedKeywordError`` -- if two good arms are not of one observation (``arm`` is *None*)

    **Usage:**

    ```python
    result = build_products(arms, self.joinSettings, mode, self.kw)
    ```
    """
    qcByArm = qcByArm or {}
    failed = {arm.arm: arm.reason for arm in arms if arm.spectrum is None}
    good = {arm.arm: arm for arm in arms if arm.spectrum is not None}
    while True:
        plan = plan_join(*(good[name].spectrum if name in good else None for name in (VIS_ARM, NIR_ARM)))
        for name in [name for name in good if name not in plan.arms]:
            failed[name] = plan.warnings[0]
            del good[name]
        if plan.kind == NO_PRODUCT:
            return product_set((), failed, plan.warnings)
        if plan.kind != JOINED:
            products, singleFailures = _single_arm_products(plan.arms, good, mode, kw, qcByArm)
            return product_set(tuple(products), {**failed, **singleFailures}, plan.warnings)
        try:
            joined = build_joined_product(good[VIS_ARM], good[NIR_ARM], settings, mode, kw)
        except JoinedKeywordError as error:
            if error.arm not in good:
                raise
            failed[error.arm] = str(error)
            del good[error.arm]
            continue
        except JoinDataError as error:
            check_same_observation(good[VIS_ARM].header, good[NIR_ARM].header)
            products, singleFailures = _single_arm_products(plan.arms, good, mode, kw, qcByArm)
            warnings = (*plan.warnings, _fallback_warning(error))
            return product_set(tuple(products), {**failed, **singleFailures}, warnings)
        return product_set((joined,), failed, plan.warnings + joined.warnings)
