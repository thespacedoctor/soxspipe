"""Doubles for ``base_recipe.clip_and_stack_with_counts``, which the science recipes call (DY-2367)."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
from astropy.nddata import CCDData

from soxspipe.commonutils.stack_counts import CountedStack, counts_of_single_frame


def counted(frame: CCDData) -> CountedStack:
    """Return the frame as a stack of one frame: nothing was clipped, and it contributes where it is not masked."""
    return CountedStack(frame, counts_of_single_frame(frame))


def counted_stack(fake: Callable[..., CCDData]) -> Callable[..., CountedStack]:
    """Return a ``clip_and_stack_with_counts`` double that answers with the frame a ``clip_and_stack`` double makes."""

    def stack(**kwargs: Any) -> CountedStack:
        return counted(fake(**kwargs))

    return stack


def unclipped_counts(shape: tuple[int, ...]) -> dict[str, np.ndarray]:
    """Return the ``clippedFrames`` and ``contributingFrames`` images of a stack of one frame that nothing clipped."""
    return {"clippedFrames": np.zeros(shape), "contributingFrames": np.ones(shape)}
