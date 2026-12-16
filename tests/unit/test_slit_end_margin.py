"""The usable slit ends of an order, and the slices whose object centre is too close to one of them (DY-2739).

The ends are measured on the whole slit of the 2D map, so neither the extraction window nor a masked band in the middle
of the slit can stand in for a slit end.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from soxspipe.commonutils import detector_lookup
from soxspipe.commonutils.slit_end_margin import (
    describe_near_slit_ends,
    near_slit_end,
    near_slit_ends,
    object_position,
    two_d_map,
    usable_slit_ends,
)

pytestmark = pytest.mark.unit

LINES = 120
COLUMNS = 60
ORDER = 3
ARCSEC_PER_PIXEL = 0.25
# THE SLIT CENTRE SITS ON COLUMN 30 OF THE FIRST LINE AND DRIFTS BY 0.05 PIXELS PER LINE, AS A TILTED ORDER DOES
CENTRE_COLUMN = 27.0
TILT_PIXELS_PER_LINE = 0.05
LIT_HALF_LENGTH = 5.4
MARGIN = 1.2


def _map() -> two_d_map:
    """A tilted order, lit to 5.4 arcsec each side of the slit centre, with 0.1 nm per detector line."""
    lines, columns = np.mgrid[0:LINES, 0:COLUMNS].astype(float)
    slit = (columns - CENTRE_COLUMN - TILT_PIXELS_PER_LINE * lines) * ARCSEC_PER_PIXEL
    isLit = np.abs(slit) <= LIT_HALF_LENGTH
    return two_d_map(
        order=np.where(isLit, ORDER, np.nan),
        wavelength=np.where(isLit, 500.0 + 0.1 * lines, np.nan),
        slit=np.where(isLit, slit, np.nan),
        dispersionAxis="x",
    )


def _masked(images: two_d_map, low: float, high: float) -> np.ndarray:
    with np.errstate(invalid="ignore"):
        return (images.slit >= low) & (images.slit <= high)


WAVELENGTHS = 500.0 + 0.1 * np.arange(LINES)


def _near(centre: float, positions: list[object_position] | None = None, mask: np.ndarray | None = None) -> list:
    positions = positions or [object_position("", mask)]
    return near_slit_ends(ORDER, WAVELENGTHS, np.full(LINES, centre), positions, _map(), MARGIN, 0.2)


def test_the_usable_ends_of_an_unmasked_order_are_its_lit_edges() -> None:
    ends = usable_slit_ends(None, _map(), ORDER)

    np.testing.assert_allclose(ends.lower, -LIT_HALF_LENGTH, atol=ARCSEC_PER_PIXEL)
    np.testing.assert_allclose(ends.upper, LIT_HALF_LENGTH, atol=ARCSEC_PER_PIXEL)
    np.testing.assert_allclose(ends.wavelength, WAVELENGTHS)


def test_the_flagged_roll_off_of_the_flat_moves_the_usable_end_inwards() -> None:
    images = _map()

    ends = usable_slit_ends(_masked(images, 4.6, 6.0), images, ORDER)

    np.testing.assert_allclose(ends.upper, 4.6, atol=ARCSEC_PER_PIXEL)
    np.testing.assert_allclose(ends.lower, -LIT_HALF_LENGTH, atol=ARCSEC_PER_PIXEL)


def test_an_unflagged_sliver_outside_the_flagged_roll_off_is_not_usable_slit() -> None:
    images = _map()

    ends = usable_slit_ends(_masked(images, 4.4, 4.9), images, ORDER)

    np.testing.assert_allclose(ends.upper, 4.4, atol=ARCSEC_PER_PIXEL)


def test_a_masked_band_inside_the_slit_is_not_a_slit_end() -> None:
    # A STAR WING THAT THE SKY FIT MASKED (DY-2738) HAS GOOD SLIT BEYOND IT
    images = _map()

    ends = usable_slit_ends(_masked(images, 1.0, 2.0), images, ORDER)

    np.testing.assert_allclose(ends.upper, LIT_HALF_LENGTH, atol=ARCSEC_PER_PIXEL)


def test_scattered_bad_pixels_do_not_move_the_usable_ends() -> None:
    images = _map()
    isBad = np.random.default_rng(1).random(images.order.shape) < 0.05

    ends = usable_slit_ends(isBad, images, ORDER)

    np.testing.assert_allclose(ends.upper, LIT_HALF_LENGTH, atol=1.5 * ARCSEC_PER_PIXEL)


def test_the_pixels_of_another_order_are_not_part_of_the_slit() -> None:
    images = _map()
    otherOrder = np.where(images.slit > 3.0, ORDER + 1, images.order)

    ends = usable_slit_ends(None, images._replace(order=otherOrder), ORDER)

    np.testing.assert_allclose(ends.upper, 3.0, atol=ARCSEC_PER_PIXEL)


def test_an_arm_that_disperses_along_the_columns_gives_the_same_ends() -> None:
    images = _map()
    transposed = two_d_map(images.order.T, images.wavelength.T, images.slit.T, "y")
    mask = _masked(images, 4.6, 6.0)

    ends, transposedEnds = usable_slit_ends(mask, images, ORDER), usable_slit_ends(mask.T, transposed, ORDER)

    np.testing.assert_array_equal(ends.upper, transposedEnds.upper)


@pytest.mark.parametrize(("arm", "dispersesAlongRows"), [("VIS", True), ("NIR", False)])
def test_the_ends_follow_the_dispersion_axis_of_the_detector_parameters(
    log: Any, arm: str, dispersesAlongRows: bool
) -> None:
    # SOXS VIS RUNS ITS WAVELENGTHS DOWN THE ROWS OF THE IMAGE AND IS ``dispersion-axis: x``, NIR THE REVERSE
    parameters = detector_lookup(log=log, settings={"instrument": "soxs"}).get(arm)
    images = _map()
    if not dispersesAlongRows:
        images = images._replace(order=images.order.T, wavelength=images.wavelength.T, slit=images.slit.T)

    ends = usable_slit_ends(None, images._replace(dispersionAxis=parameters["dispersion-axis"]), ORDER)

    np.testing.assert_allclose(ends.wavelength, WAVELENGTHS)
    np.testing.assert_allclose(ends.upper, LIT_HALF_LENGTH, atol=ARCSEC_PER_PIXEL)


@pytest.mark.parametrize("order", [ORDER, ORDER + 5], ids=["all-masked", "not-in-map"])
def test_an_order_with_no_usable_slit_has_no_ends(order: int) -> None:
    images = _map()

    ends = usable_slit_ends(np.ones(images.order.shape, dtype=bool), images, order)

    assert ends.wavelength.size == 0


@pytest.mark.parametrize("side", [1, -1], ids=["upper-end", "lower-end"])
@pytest.mark.parametrize(("clearance", "isNear"), [(0.8, True), (1.6, False)], ids=["inside", "outside"])
def test_an_object_centre_is_near_the_end_only_within_the_margin(side: int, clearance: float, isNear: bool) -> None:
    # AN OBJECT 1.6 ARCSEC FROM THE END HELD HALF ITS PEAK WITHIN THE MARGIN, AND FAILED BEFORE DY-2739
    nearEnds = _near(side * (LIT_HALF_LENGTH - clearance))

    assert bool(nearEnds) is isNear


def test_an_object_centre_beyond_the_usable_end_is_near_it() -> None:
    images = _map()

    assert _near(4.5, mask=_masked(images, 3.5, 6.0))


def test_the_second_nod_position_is_checked_against_its_own_frame_and_named() -> None:
    # A IS CLEAR OF BOTH ENDS. B IS 5.5 ARCSEC HIGHER, 0.9 ARCSEC FROM THE UPPER END
    positions = [object_position("A", None), object_position("B", None, {ORDER: 5.5})]

    [near] = _near(-1.0, positions)

    assert (near.order, near.position, near.fraction) == (ORDER, "B", 1.0)
    assert near.objectArcsec == pytest.approx(4.5)
    assert near.slitEndArcsec == pytest.approx(LIT_HALF_LENGTH, abs=ARCSEC_PER_PIXEL)
    assert (near.wavelengthMin, near.wavelengthMax) == (WAVELENGTHS[0], WAVELENGTHS[-1])


def test_an_order_is_near_the_end_only_when_enough_of_its_slices_are() -> None:
    centres = np.full(LINES, 0.0)
    centres[: LINES // 10] = LIT_HALF_LENGTH - 0.5

    few = near_slit_ends(ORDER, WAVELENGTHS, centres, [object_position("", None)], _map(), MARGIN, 0.2)
    centres[: LINES // 2] = LIT_HALF_LENGTH - 0.5
    [many] = near_slit_ends(ORDER, WAVELENGTHS, centres, [object_position("", None)], _map(), MARGIN, 0.2)

    assert few == []
    assert many.fraction == pytest.approx(0.5)


def test_an_order_with_no_usable_slit_cannot_be_checked_and_returns_none() -> None:
    assert _near(0.0, mask=np.ones((LINES, COLUMNS), dtype=bool)) is None


def test_the_description_names_the_nod_position_and_the_real_slit_end() -> None:
    near = near_slit_end(3, 431.6, 541.0, 0.61, "B", 4.3, 5.0)
    stare = near_slit_end(1, 551.0, 650.0, 0.3, "", -4.5, -5.4)

    description = describe_near_slit_ends([near, stare])

    assert description == (
        "order 3: the object at nod position B is at +4.30 arcsec, 0.70 arcsec from the usable slit end at +5.00 "
        "arcsec; order 1: the object is at -4.50 arcsec, 0.90 arcsec from the usable slit end at -5.40 arcsec"
    )


def test_the_description_says_when_the_object_is_beyond_the_usable_end() -> None:
    description = describe_near_slit_ends([near_slit_end(3, 431.6, 541.0, 1.0, "B", 5.3, 5.0)])

    assert description == (
        "order 3: the object at nod position B is at +5.30 arcsec, 0.30 arcsec beyond the usable slit end at +5.00 "
        "arcsec"
    )
