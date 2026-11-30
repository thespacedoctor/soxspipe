#!/usr/bin/env python
"""
*The settings of the join of the UV-VIS and the NIR spectrum*

The ``soxs-join`` block of the user settings holds the cut, the windows that the NIR scale factor is measured in, the
telluric regions it leaves out, the clip, and the scale factors that give no warning. ``read_join_settings`` checks
them and returns them as a ``join_settings``. See ``join_spectra`` for the join.

:Author:
    David Young

:Date Created:
    November 30, 2026
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

# THE BLOCK OF THE USER SETTINGS THAT HOLDS THE JOIN SETTINGS
SETTINGS_BLOCK = "soxs-join"
JOIN_WAVELENGTH_KEY = "join-wavelength-nm"
SCALE_WINDOWS_KEY = "scale-windows-nm"
TELLURIC_REGIONS_KEY = "telluric-regions-nm"
CLIP_SIGMA_KEY = "scale-clip-sigma"
CLIP_ITERATIONS_KEY = "scale-clip-iterations"
MIN_BINS_KEY = "scale-min-bins"
ACCEPTABLE_RANGE_KEY = "scale-acceptable-range"


@dataclass(frozen=True)
class join_settings:
    """*the settings of the join, read from the* ``soxs-join`` *block*

    **Key Arguments:**

    - ``joinWavelengthNm`` -- the wavelength (nm) of the cut, before it is snapped to a NIR bin edge
    - ``scaleWindowsNm`` -- the ``(lower, upper)`` wavelength windows (nm) that the NIR scale factor is measured in
    - ``telluricRegionsNm`` -- the ``(lower, upper)`` telluric regions (nm) whose bins the scale factor leaves out
    - ``clipSigma`` -- the sigma-clip limit, in robust standard deviations (1.4826 MAD)
    - ``clipIterations`` -- the largest number of clipping passes
    - ``minBins`` -- the fewest bins each arm needs in the windows to measure a scale factor
    - ``acceptableScaleRange`` -- the ``(lower, upper)`` scale factors that give no warning
    """

    joinWavelengthNm: float
    scaleWindowsNm: tuple[tuple[float, float], ...]
    telluricRegionsNm: tuple[tuple[float, float], ...]
    clipSigma: float
    clipIterations: int
    minBins: int
    acceptableScaleRange: tuple[float, float]


def _number(block: Mapping[str, Any], key: str, allowZero: bool = False) -> float:
    """*read a number from the block, or raise an error that names the key*

    **Key Arguments:**

    - ``block`` -- the ``soxs-join`` block
    - ``key`` -- the key to read
    - ``allowZero`` -- *True* when 0 is a valid value, otherwise the value has to be above 0

    **Return:**

    - ``value`` -- the value as a float
    """
    value = block[key]
    isNumber = isinstance(value, (int, float)) and not isinstance(value, bool)
    if not isNumber or value < 0 or (value == 0 and not allowZero):
        kind = "a number of 0 or more" if allowZero else "a positive number"
        raise ValueError(f"'{SETTINGS_BLOCK}: {key}' needs {kind}, found {value!r}.")
    return float(value)


def _ranges(block: Mapping[str, Any], key: str, isRequired: bool) -> tuple[tuple[float, float], ...]:
    """*read a list of* ``[lower, upper]`` *wavelength ranges from the block, or raise an error that names the key*

    **Key Arguments:**

    - ``block`` -- the ``soxs-join`` block
    - ``key`` -- the key to read
    - ``isRequired`` -- *True* when the list must not be empty

    **Return:**

    - ``ranges`` -- the ``(lower, upper)`` pairs, each with ``0 < lower < upper``
    """
    value = block[key]
    pairs = [tuple(pair) for pair in value] if isinstance(value, Sequence) and not isinstance(value, str) else []
    isValid = all(len(pair) == 2 and 0 < pair[0] < pair[1] for pair in pairs) and len(pairs) == len(value)
    if not isValid or (isRequired and not pairs):
        raise ValueError(f"'{SETTINGS_BLOCK}: {key}' needs a list of [lower, upper] ranges in nm, found {value!r}.")
    return tuple((float(lower), float(upper)) for lower, upper in pairs)


def read_join_settings(settings: Mapping[str, Any]) -> join_settings:
    """*read the join settings from the user settings*

    **Key Arguments:**

    - ``settings`` -- the user settings, holding a ``soxs-join`` block

    **Return:**

    - ``joinSettings`` -- the checked ``join_settings``

    **Raises:**

    - ``ValueError`` -- if the block or a key is missing, or a value cannot work (a window with its lower edge at or
      above its upper edge, a scale range that does not rise, or a limit that is not positive)
    """
    if SETTINGS_BLOCK not in settings:
        raise ValueError(
            f"The settings have no '{SETTINGS_BLOCK}' block. Run 'soxspipe prep' to add the missing settings."
        )
    block = settings[SETTINGS_BLOCK]
    missing = [
        key
        for key in (
            JOIN_WAVELENGTH_KEY,
            SCALE_WINDOWS_KEY,
            TELLURIC_REGIONS_KEY,
            CLIP_SIGMA_KEY,
            CLIP_ITERATIONS_KEY,
            MIN_BINS_KEY,
            ACCEPTABLE_RANGE_KEY,
        )
        if key not in block
    ]
    if missing:
        raise ValueError(f"The '{SETTINGS_BLOCK}' settings lack the key(s) {', '.join(missing)}.")
    (scaleRange,) = _ranges({ACCEPTABLE_RANGE_KEY: [block[ACCEPTABLE_RANGE_KEY]]}, ACCEPTABLE_RANGE_KEY, True)
    return join_settings(
        joinWavelengthNm=_number(block, JOIN_WAVELENGTH_KEY),
        scaleWindowsNm=_ranges(block, SCALE_WINDOWS_KEY, True),
        telluricRegionsNm=_ranges(block, TELLURIC_REGIONS_KEY, False),
        clipSigma=_number(block, CLIP_SIGMA_KEY),
        clipIterations=int(_number(block, CLIP_ITERATIONS_KEY, allowZero=True)),
        minBins=int(_number(block, MIN_BINS_KEY)),
        acceptableScaleRange=scaleRange,
    )
