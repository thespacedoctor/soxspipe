#!/usr/bin/env python
"""
*The per-pixel counts of the frames a stack clipped and the frames that contributed to it*

``base_recipe.clip_and_stack_with_counts`` returns them beside the stack as a ``CountedStack``. They are a value of
their own, not attributes of the stacked frame: a copy of a frame or arithmetic on it does not carry attributes, so
counts hung on it would be lost without a sign.

The counts of the stacks that make one difference frame (A-B, ON-OFF) are pooled by adding them, so the clipped
fraction of the difference is the clipped frames over all the frames of both stacks.

:Author:
    David Young

:Date Created:
    December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Sequence

    from astropy.nddata import CCDData

# THE TYPE OF THE PER-PIXEL COUNT OF FRAMES. IT HOLDS A STACK OF UP TO 65535 FRAMES
STACK_COUNT_DTYPE = "uint16"


@dataclass(frozen=True)
class StackCounts:
    """*the frames a stack clipped and the frames that contributed to it, at each pixel*

    **Key Arguments:**

    - ``clipped`` -- the number of frames the sigma clip removed at each pixel. A frame that an input mask already left
      out is not counted
    - ``contributing`` -- the number of frames that went into the clip at each pixel: all of them less the ones an input
      mask left out

    The arrays hold whole frames (``STACK_COUNT_DTYPE``) when a stack makes them and when ``pool_stack_counts`` adds
    them (32-bit integers). ``rectified_frame.combine_shifted_counts`` returns float pseudo-counts that count some
    frames twice. Only the ratio of ``clipped`` to ``contributing`` is used downstream (``QUAL_STACK_REJECTED``).
    """

    clipped: np.ndarray
    contributing: np.ndarray


class CountedStack(NamedTuple):
    """*a stacked frame and its counts*

    **Key Arguments:**

    - ``stack`` -- the stacked frame
    - ``counts`` -- the ``StackCounts`` of the stack
    """

    stack: CCDData
    counts: StackCounts


def counts_of_single_frame(frame: CCDData) -> StackCounts:
    """*the counts of a stack of one frame, which is the frame itself*

    **Key Arguments:**

    - ``frame`` -- the one frame

    **Return:**

    - ``counts`` -- nothing was clipped, and the frame contributes where its mask does not flag the pixel
    """
    isMasked = np.zeros(np.shape(frame.data), dtype=bool) if frame.mask is None else np.asarray(frame.mask, bool)
    return StackCounts(
        clipped=np.zeros(isMasked.shape, dtype=STACK_COUNT_DTYPE),
        contributing=(~isMasked).astype(STACK_COUNT_DTYPE),
    )


def pool_stack_counts(counts: Sequence[StackCounts]) -> StackCounts:
    """*the counts of the frames of several stacks taken together*

    **Key Arguments:**

    - ``counts`` -- the counts of the stacks of one difference frame, or the one stack of a stare frame

    **Return:**

    - ``pooled`` -- the clipped frames and the contributing frames of all the stacks, added pixel by pixel as 32-bit
      integers, which do not wrap

    **Raises:**

    - ``ValueError`` -- if there is no stack to pool

    **Usage:**

    ```python
    pooled = pool_stack_counts([aStack.counts, bStack.counts])
    ```
    """
    if not counts:
        raise ValueError("There is no stack to pool the counts of.")
    return StackCounts(
        clipped=sum(np.asarray(one.clipped, dtype=np.int32) for one in counts),
        contributing=sum(np.asarray(one.contributing, dtype=np.int32) for one in counts),
    )
