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
    check_slit_ends,
    describe_near_slit_ends,
    near_slit_end,
    object_position,
    position_check,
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


def _checks(
    centres: float | np.ndarray,
    positions: list[object_position] | None = None,
    mask: np.ndarray | None = None,
    images: two_d_map | None = None,
) -> list[position_check]:
    images = images or _map()
    wavelengths = 500.0 + 0.1 * np.arange(images.order.shape[0])
    positions = positions or [object_position("", mask)]
    return check_slit_ends(
        ORDER, wavelengths, np.broadcast_to(centres, wavelengths.shape), positions, images, MARGIN, 0.2
    )


def _near(centre: float, positions: list[object_position] | None = None, mask: np.ndarray | None = None) -> list:
    return [check.nearEnd for check in _checks(centre, positions, mask) if check.nearEnd]


def _binned_map(arcsecPerPixel: float, tiltPixelsPerLine: float, lines: int = 300) -> two_d_map:
    """An order lit to 5.4 arcsec each side of the slit centre, at the pixel scale of one arm and binning."""
    halfPixels = LIT_HALF_LENGTH / arcsecPerPixel
    columnCount = int(2 * halfPixels + tiltPixelsPerLine * lines) + 10
    rows, columns = np.mgrid[0:lines, 0:columnCount].astype(float)
    slit = (columns - halfPixels - 4 - tiltPixelsPerLine * rows) * arcsecPerPixel
    isLit = np.abs(slit) <= LIT_HALF_LENGTH
    images = (np.where(isLit, image, np.nan) for image in (np.full_like(slit, ORDER), 500.0 + 0.1 * rows, slit))
    return two_d_map(*images, dispersionAxis="x")


def _along_columns(images: two_d_map) -> two_d_map:
    return two_d_map(images.order.T, images.wavelength.T, images.slit.T, "y")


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
    transposed = _along_columns(images)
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

    assert not np.isfinite(ends.upper).any()
    assert not np.isfinite(ends.lower).any()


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

    [few] = _checks(centres)
    centres[: LINES // 2] = LIT_HALF_LENGTH - 0.5
    [many] = _checks(centres)

    assert few.nearEnd is None
    assert many.nearEnd is not None
    assert many.nearEnd.fraction == pytest.approx(0.5)


def test_an_order_with_no_usable_slit_has_no_checked_slice() -> None:
    assert _checks(0.0, mask=np.ones((LINES, COLUMNS), dtype=bool)) == [position_check(ORDER, "", 0.0, None)]


@pytest.mark.parametrize("alongColumns", [False, True], ids=["along-rows", "along-columns"])
@pytest.mark.parametrize("tilt", [0.0, 0.01, 0.05], ids=["straight", "slight-tilt", "tilt"])
@pytest.mark.parametrize(
    "arcsecPerPixel",
    [0.16, 0.21, 0.272, 0.32, 0.329, 0.544],
    ids=["xsh-1x1", "xsh-nir", "soxs-vis-1x1", "xsh-1x2-2x2", "soxs-nir", "soxs-vis-2x1-2x2"],
)
def test_the_ends_are_found_at_the_pixel_scale_of_each_supported_binning(
    arcsecPerPixel: float, tilt: float, alongColumns: bool
) -> None:
    # THE PIXELS OF A 2x BINNED SLIT ARE WIDER THAN A FIXED WINDOW OF 0.35 ARCSEC, WHICH LEFT GAPS BETWEEN THEM
    images = _binned_map(arcsecPerPixel, tilt)
    images = _along_columns(images) if alongColumns else images

    ends = usable_slit_ends(None, images, ORDER)

    assert ends.upper.size == 300
    np.testing.assert_allclose(ends.upper, LIT_HALF_LENGTH, atol=arcsecPerPixel)
    np.testing.assert_allclose(ends.lower, -LIT_HALF_LENGTH, atol=arcsecPerPixel)


@pytest.mark.parametrize("arcsecPerPixel", [0.272, 0.544], ids=["1x1", "2x2"])
def test_the_flagged_roll_off_is_found_at_each_binning(arcsecPerPixel: float) -> None:
    images = _binned_map(arcsecPerPixel, 0.01)

    ends = usable_slit_ends(_masked(images, 3.5, 6.0), images, ORDER)

    np.testing.assert_allclose(ends.upper, 3.5, atol=arcsecPerPixel)


GAP = slice(100, 250)


def _gap_mask(images: two_d_map) -> np.ndarray:
    """Every pixel flagged on lines 100 to 249 of 300, so no slit end is measured there."""
    mask = np.zeros(images.order.shape, dtype=bool)
    mask[GAP] = True
    return mask


def test_the_ends_are_not_measured_in_a_gap_along_the_dispersion() -> None:
    images = _binned_map(0.272, 0.01)

    ends = usable_slit_ends(_gap_mask(images), images, ORDER)

    assert not np.isfinite(ends.upper[101:249]).any()
    # ON A TILTED ORDER A SLIT POSITION LOSES HALF ITS GOOD PIXELS A FEW LINES BEFORE THE GAP
    assert np.isfinite(ends.upper[:90]).all()
    assert np.isfinite(ends.upper[260:]).all()


def test_slices_in_a_gap_along_the_dispersion_are_unchecked() -> None:
    # THE OBJECT IS NEAR THE END ONLY IN THE MIDDLE OF THE GAP, WHERE THE END IS NOT KNOWN
    images = _binned_map(0.272, 0.01)
    centres = np.zeros(300)
    centres[130:220] = LIT_HALF_LENGTH - 0.5

    [check] = _checks(centres, mask=_gap_mask(images), images=images)

    # 150 LINES ARE MASKED. THOSE WITHIN HALF THE 51-PIXEL WINDOW OF A MEASURED END ARE STILL CHECKED
    assert check.nearEnd is None
    assert check.checkedFraction == pytest.approx(200 / 300, abs=0.06)


def test_the_fraction_is_taken_over_the_checked_slices_only() -> None:
    # NEAR THE END ON LINES 0 TO 39: 13% OF ALL SLICES, BUT 33% OF THE 120 SLICES THAT CAN BE CHECKED
    images = _binned_map(0.272, 0.01)
    mask = np.zeros(images.order.shape, dtype=bool)
    mask[95:] = True
    centres = np.zeros(300)
    centres[:40] = LIT_HALF_LENGTH - 0.5

    [check] = _checks(centres, mask=mask, images=images)

    assert check.checkedFraction == pytest.approx(0.4, abs=0.03)
    assert check.nearEnd is not None
    assert check.nearEnd.fraction == pytest.approx(1 / 3, abs=0.03)


def test_slices_with_no_finite_object_centre_are_unchecked() -> None:
    centres = np.full(LINES, np.nan)
    centres[:20] = LIT_HALF_LENGTH - 0.5

    [check] = _checks(centres)

    assert check.checkedFraction == pytest.approx(20 / LINES)
    assert check.nearEnd is not None
    assert (check.nearEnd.fraction, check.nearEnd.checkedFraction) == (1.0, check.checkedFraction)


def test_slices_far_outside_the_wavelengths_of_the_map_are_unchecked() -> None:
    wavelengths = np.array([499.9, 505.0, 530.0, np.nan])

    [check] = check_slit_ends(ORDER, wavelengths, np.zeros(4), [object_position("", None)], _map(), MARGIN, 0.2)

    assert check.checkedFraction == pytest.approx(0.5)


@pytest.mark.parametrize("nearPosition", ["A", "B"])
def test_a_position_that_cannot_be_checked_does_not_hide_a_failure_at_the_other(nearPosition: str) -> None:
    allMasked = np.ones((LINES, COLUMNS), dtype=bool)
    positions = [object_position(name, None if name == nearPosition else allMasked) for name in ("A", "B")]

    checks = {check.position: check for check in _checks(LIT_HALF_LENGTH - 0.5, positions)}

    assert [name for name, check in checks.items() if check.nearEnd] == [nearPosition]
    assert sorted(check.checkedFraction for check in checks.values()) == [0.0, 1.0]


def test_a_position_with_no_offset_for_the_order_is_unchecked() -> None:
    # WITHOUT ITS OFFSET THE POSITION IS UNKNOWN. IT MUST NOT BE JUDGED AT THE OBJECT TRACE OF THE OTHER POSITION
    [check] = _checks(0.0, [object_position("B", None, {ORDER + 1: 5.0})])

    assert check == position_check(ORDER, "B", 0.0, None)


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


def test_the_description_says_when_only_part_of_the_order_was_checked() -> None:
    description = describe_near_slit_ends([near_slit_end(3, 431.6, 541.0, 1.0, "A", 4.3, 5.0, 0.4)])

    assert description.endswith("at +5.00 arcsec (40% of the slices checked)")
