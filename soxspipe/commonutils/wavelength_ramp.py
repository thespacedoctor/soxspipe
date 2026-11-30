"""A static wavelength ramp at the red end of an order, carried by the dispersion map (DY-2473).

The NIR spatial solution has no arc line near the red ends of orders 13 and 14: the polynomial runs 270 to 310 px past
its last line there, and it reads the same OH sky lines 0.3 to 0.5 Å away from the neighbouring order. A ramp fixes that
from the OH lines. It adds ``slope * (wavelength - joint)`` to the wavelength the polynomial gives, for the wavelengths
beyond the ``joint`` of the order, and nothing below it. The joint is the last arc line the spatial solution keeps, so
the ramp leaves the arc fit alone.

The spatial solution writes each ramp into the header of its dispersion map (``ESO PRO WLRAMP<order> JOINT`` and
``SLOPE``). ``dispersion_map_to_pixel_arrays`` reads them back and takes the ramp off a wavelength before it evaluates
the polynomial, so every consumer of the map (the 2D wavelength image, the rectification and the extraction) places the
true wavelength at the pixel the ramp implies. The slopes belong to the solution they were measured on, which is why
they travel with it. A map with no ramp cards is unchanged.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from typing import Any, NamedTuple

import numpy as np

ANGSTROM_PER_NM = 10.0
# A SLOPE OF 1 Å/NM WOULD ALREADY BE 25 TIMES THE FITTED ONES, AND IT KEEPS THE RAMP INVERTIBLE (1 + SLOPE / 10 > 0)
MAX_ABS_SLOPE_ANGSTROM_PER_NM = 1.0

APPLY_SETTING = "apply"
ORDERS_SETTING = "orders"
BLOCK_KEYS = (APPLY_SETTING, ORDERS_SETTING)
JOINT_SETTING = "joint-nm"
SLOPE_SETTING = "slope-angstrom-per-nm"
RAMP_SETTING_KEYS = (JOINT_SETTING, SLOPE_SETTING)

CARD_PREFIX = "ESO PRO WLRAMP"
JOINT_CARD = "JOINT"
SLOPE_CARD = "SLOPE"
_CARD_PATTERN = re.compile(rf"{CARD_PREFIX}(\d+) ({JOINT_CARD}|{SLOPE_CARD})")


class order_end_ramp(NamedTuple):
    """*the ramp of one order: it starts at a joint and grows linearly beyond it*

    **Key Arguments:**

    - ``jointNm`` -- the wavelength (nm) where the ramp starts, the last arc line the spatial solution keeps
    - ``slopeAngstromPerNm`` -- how fast the correction grows beyond the joint (Å per nm)

    **Return:**

    - ``ramp`` -- a named tuple of the two values

    **Usage:**

    ```python
    ramp = order_end_ramp(jointNm=1549.097, slopeAngstromPerNm=0.040)
    ```
    """

    jointNm: float
    slopeAngstromPerNm: float


def _is_finite_number(value: Any) -> bool:
    """*whether the value is a finite int or float (a bool is not a number here)*"""
    import math

    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _order_number(key: Any) -> int:
    """*the order number of a settings key, a whole number or its text, or raise* ``ValueError``"""
    if isinstance(key, int) and not isinstance(key, bool):
        return key
    if isinstance(key, str) and key.strip().isdigit():
        return int(key)
    raise ValueError(f"the wavelength-ramps setting needs an order number as a key, got {key!r}")


def _read_one_ramp(order: int, entry: Any) -> order_end_ramp:
    """*the validated ramp of one order, or raise* ``ValueError``"""
    if not isinstance(entry, Mapping):
        raise ValueError(f"the wavelength-ramps entry of order {order} must be a mapping, got {entry!r}")
    unknown = sorted(set(entry) - set(RAMP_SETTING_KEYS))
    if unknown:
        raise ValueError(
            f"the wavelength-ramps entry of order {order} has no key {unknown[0]!r} (known keys: {RAMP_SETTING_KEYS})"
        )
    for key in RAMP_SETTING_KEYS:
        if key not in entry:
            raise ValueError(f"the wavelength-ramps entry of order {order} has no {key}")
    joint, slope = entry[JOINT_SETTING], entry[SLOPE_SETTING]
    if not (_is_finite_number(joint) and joint > 0):
        raise ValueError(f"the wavelength-ramps {JOINT_SETTING} of order {order} must be a number > 0, got {joint!r}")
    if not (_is_finite_number(slope) and abs(slope) <= MAX_ABS_SLOPE_ANGSTROM_PER_NM):
        raise ValueError(
            f"the wavelength-ramps {SLOPE_SETTING} of order {order} must be a number between "
            f"-{MAX_ABS_SLOPE_ANGSTROM_PER_NM} and {MAX_ABS_SLOPE_ANGSTROM_PER_NM}, got {slope!r}"
        )
    return order_end_ramp(float(joint), float(slope))


def read_ramp_settings(block: Any) -> dict[int, order_end_ramp]:
    """*read the ``wavelength-ramps`` settings block of the spatial solution*

    The block is ``{apply: bool, orders: {<order>: {joint-nm, slope-angstrom-per-nm}}}``. ``apply: false`` is the off
    switch. It is a key of its own, so the settings migration, which adds a key the settings lack, cannot switch the
    ramps back on by re-adding the orders.

    **Key Arguments:**

    - ``block`` -- the ``wavelength-ramps`` mapping, or *None* or empty when the arm has none. A block without
      ``apply`` applies its orders

    **Return:**

    - ``ramps`` -- ``{order: order_end_ramp}``, empty when ``apply`` is false

    **Raises:**

    - ``ValueError`` -- on a block that is no mapping, an unknown key, an ``apply`` that is no bool, a key of
      ``orders`` that is no order number, an unknown or missing entry key, or a value that cannot be applied

    **Usage:**

    ```python
    ramps = read_ramp_settings(self.recipeSettings.get("wavelength-ramps"))
    ```
    """
    if block is None:
        return {}
    if not isinstance(block, Mapping):
        raise ValueError(f"the wavelength-ramps setting must be a mapping with apply and orders, got {block!r}")
    unknown = sorted(set(block) - set(BLOCK_KEYS), key=str)
    if unknown:
        raise ValueError(f"the wavelength-ramps setting has no key {unknown[0]!r} (known keys: {BLOCK_KEYS})")
    isApplied = block.get(APPLY_SETTING, True)
    if not isinstance(isApplied, bool):
        raise ValueError(f"the wavelength-ramps {APPLY_SETTING} must be True or False, got {isApplied!r}")
    if not isApplied:
        return {}
    orders = block.get(ORDERS_SETTING, {})
    if not isinstance(orders, Mapping):
        raise ValueError(
            f"the wavelength-ramps {ORDERS_SETTING} must be a mapping of order numbers to ramps, got {orders!r}"
        )
    ramps = {}
    for key, entry in orders.items():
        order = _order_number(key)
        ramps[order] = _read_one_ramp(order, entry)
    return ramps


def ramp_cards(ramps: Mapping[int, order_end_ramp]) -> list[tuple[str, Any, str]]:
    """*the header cards that carry the ramps in a dispersion map*

    **Key Arguments:**

    - ``ramps`` -- ``{order: order_end_ramp}``

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples, a joint and a slope for each order

    **Usage:**

    ```python
    for keyword, value, comment in ramp_cards(ramps):
        set_header_card(header, keyword, value, comment)
    ```
    """
    cards: list[tuple[str, Any, str]] = []
    for order in sorted(ramps):
        ramp = ramps[order]
        cards.append((f"{CARD_PREFIX}{order} {JOINT_CARD}", ramp.jointNm, f"[nm] order {order} wavelength ramp starts"))
        cards.append(
            (f"{CARD_PREFIX}{order} {SLOPE_CARD}", ramp.slopeAngstromPerNm, f"[Angstrom/nm] order {order} ramp slope")
        )
    return cards


def ramps_from_header(header: Mapping[str, Any]) -> dict[int, order_end_ramp]:
    """*the ramps a dispersion map header carries, none for a header with no ramp cards*

    **Key Arguments:**

    - ``header`` -- the primary header of a dispersion map

    **Return:**

    - ``ramps`` -- ``{order: order_end_ramp}``

    **Raises:**

    - ``ValueError`` -- when an order has a joint card but no slope card, or the other way round

    **Usage:**

    ```python
    ramps = ramps_from_header(fits.getheader(dispersionMapPath))
    ```
    """
    values: dict[int, dict[str, float]] = {}
    for keyword in header:
        match = _CARD_PATTERN.fullmatch(keyword)
        if match:
            values.setdefault(int(match.group(1)), {})[match.group(2)] = float(header[keyword])
    ramps = {}
    for order, found in values.items():
        if set(found) != {JOINT_CARD, SLOPE_CARD}:
            raise ValueError(
                f"the dispersion map header has only one of the JOINT and SLOPE ramp cards of order {order}"
            )
        ramps[order] = order_end_ramp(found[JOINT_CARD], found[SLOPE_CARD])
    return ramps


def _per_order_arrays(
    orders: Sequence[float] | np.ndarray, ramps: Mapping[int, order_end_ramp]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """*the joint, slope and has-a-ramp flag of the ramp that applies to each order (NaN joints where none does)*"""
    orderArray = np.asarray(orders, dtype=float)
    joints = np.full(orderArray.shape, np.nan)
    slopes = np.zeros(orderArray.shape)
    for order, ramp in ramps.items():
        isOrder = orderArray == order
        joints[isOrder] = ramp.jointNm
        slopes[isOrder] = ramp.slopeAngstromPerNm
    return joints, slopes, ~np.isnan(joints)


def ramp_correction_angstrom(
    orders: Sequence[float] | np.ndarray,
    wavelengthsNm: Sequence[float] | np.ndarray,
    ramps: Mapping[int, order_end_ramp],
) -> np.ndarray:
    """*the correction (Å) to add to the wavelengths a dispersion map's polynomial gives*

    **Key Arguments:**

    - ``orders`` -- the order of each wavelength
    - ``wavelengthsNm`` -- the wavelengths (nm) the polynomial gives
    - ``ramps`` -- ``{order: order_end_ramp}``

    **Return:**

    - ``correction`` -- ``slope * (wavelength - joint)`` (Å) beyond the joint of an order with a ramp, 0 elsewhere

    **Usage:**

    ```python
    correction = ramp_correction_angstrom([13], [1565.0], ramps)
    ```
    """
    wavelengths = np.asarray(wavelengthsNm, dtype=float)
    joints, slopes, hasRamp = _per_order_arrays(orders, ramps)
    distance = np.where(hasRamp, np.clip(wavelengths - joints, 0.0, None), 0.0)
    return slopes * distance


def polynomial_wavelengths_nm(
    orders: Sequence[float] | np.ndarray,
    wavelengthsNm: Sequence[float] | np.ndarray,
    ramps: Mapping[int, order_end_ramp],
) -> np.ndarray:
    """*the wavelengths (nm) to give a dispersion map's polynomial to find the pixel of the true wavelengths*

    The ramp is linear beyond its joint, so taking it off is exact: ``joint + (true - joint) / (1 + slope / 10)``.

    **Key Arguments:**

    - ``orders`` -- the order of each wavelength
    - ``wavelengthsNm`` -- the true wavelengths (nm)
    - ``ramps`` -- ``{order: order_end_ramp}``

    **Return:**

    - ``wavelengths`` -- the polynomial wavelengths (nm), the true ones where no ramp applies

    **Usage:**

    ```python
    polynomialNm = polynomial_wavelengths_nm(orderPixelTable["order"], orderPixelTable["wavelength"], ramps)
    ```
    """
    wavelengths = np.asarray(wavelengthsNm, dtype=float)
    if not ramps:
        return wavelengths
    joints, slopes, hasRamp = _per_order_arrays(orders, ramps)
    isBeyond = hasRamp & (wavelengths > joints)
    scale = 1.0 + slopes / ANGSTROM_PER_NM
    return np.where(isBeyond, joints + (wavelengths - joints) / scale, wavelengths)
