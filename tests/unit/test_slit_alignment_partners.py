"""Which partner frame each frame of an alignment group is subtracted from (DY-2701)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.slit_alignment import _partner_indices

pytestmark = pytest.mark.unit

MJD_KEY = "MJD-OBS"


class FakeFrame:
    """A frame that carries only a header with its MJD."""

    def __init__(self, mjd: float) -> None:
        self.header = {MJD_KEY: mjd}


def _frames(mjds: list[float]) -> list[FakeFrame]:
    return [FakeFrame(mjd) for mjd in mjds]


def test_equal_numbers_pair_the_frames_in_time_order() -> None:
    # ARRANGE
    frames = _frames([3.0, 1.0, 2.0])
    partners = _frames([1.5, 3.5, 2.5])

    # ACT
    partnerOf = _partner_indices(frames, partners, MJD_KEY)

    # ASSERT
    assert partnerOf == {1: 0, 2: 2, 0: 1}


def test_fewer_partners_pair_each_frame_with_the_partner_nearest_in_time() -> None:
    # ARRANGE: TEN A FRAMES, THEN FIVE B FRAMES
    frames = _frames([float(index) for index in range(10)])
    partners = _frames([10.0, 11.0, 12.0, 13.0, 14.0])

    # ACT
    partnerOf = _partner_indices(frames, partners, MJD_KEY)

    # ASSERT
    assert partnerOf == dict.fromkeys(range(10), 0)


def test_more_partners_pair_each_frame_with_the_partner_nearest_in_time() -> None:
    # ARRANGE
    frames = _frames([10.0, 14.0])
    partners = _frames([float(index) for index in range(10)])

    # ACT
    partnerOf = _partner_indices(frames, partners, MJD_KEY)

    # ASSERT
    assert partnerOf == {0: 9, 1: 9}


def test_an_interleaved_sequence_with_fewer_partners_uses_the_neighbouring_partner() -> None:
    # ARRANGE: A B A B A
    frames = _frames([0.0, 2.0, 4.0])
    partners = _frames([1.1, 3.1])

    # ACT
    partnerOf = _partner_indices(frames, partners, MJD_KEY)

    # ASSERT
    assert partnerOf == {0: 0, 1: 0, 2: 1}


def test_a_frame_midway_between_two_partners_uses_the_earlier_one() -> None:
    # ARRANGE
    frames = _frames([2.0])
    partners = _frames([3.0, 1.0, 4.0])

    # ACT
    partnerOf = _partner_indices(frames, partners, MJD_KEY)

    # ASSERT
    assert partnerOf == {0: 1}
