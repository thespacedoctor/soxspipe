"""Pixels outside their order's ``WLMIN``-``WLMAX`` window stay out of the stare sky fit and come out flagged (DY-2661).

The window is the one extraction uses: ``WLMIN``/``WLMAX`` of the spectral format table, or ``WLMINFUL``/``WLMAXFUL``
where the table has no ``WLMIN`` column. Light beyond it, such as an optical ghost below ``WLMIN`` in VIS order 1, is
never extracted, so it is not modelled either: its sky model and sky-subtracted data are 0 and flagged in ``QUAL``.
"""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.subtract_sky import subtract_sky
from tests.factories import instrument_header

pytestmark = pytest.mark.unit

subtractSkyModule = importlib.import_module("soxspipe.commonutils.subtract_sky")

FRAME_SHAPE = (3, 4)
# ORDER 1 FILLS DETECTOR ROW 0 AND ORDER 3 ROW 1; ORDER 7 (ROW 2) IS NOT IN THE SPECTRAL FORMAT TABLE
MAP_TABLE = pd.DataFrame(
    {
        "order": [1, 1, 1, 1, 3, 3, 3, 3, 7, 7, 7, 7],
        "x": [0, 1, 2, 3] * 3,
        "y": [0] * 4 + [1] * 4 + [2] * 4,
        "wavelength": [530.0, 538.0, 600.0, 675.5, 431.5, 500.0, 541.0, 545.0, 100.0, 200.0, 300.0, 400.0],
        "slit_position": [-5.0, 0.0, 5.0, 0.0] * 3,
    }
)
# THE (ORDER, WLMIN, WLMAX) ROWS OF THE STUB SPECTRAL FORMAT TABLE, AS IN THE SOXS VIS TABLE
FORMAT_ROWS = [(1, 538.0, 675.0), (3, 431.5, 541.0)]
FORMAT_WINDOWS = {order: (wlMin, wlMax) for order, wlMin, wlMax in FORMAT_ROWS}
# DETECTOR (ROW, COLUMN) PIXELS OUTSIDE THEIR ORDER'S WINDOW; THE WINDOW LIMITS THEMSELVES ARE INSIDE IT
OUTSIDE_PIXELS = {(0, 0), (0, 3), (1, 3)}
INSIDE_PIXELS = {(0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2), (2, 3)}
SKY_MODEL = 4.0


@pytest.fixture
def stubbed_collaborators(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> list[dict[str, Any]]:
    """Replace the file-reading and plotting collaborators; record each read of the spectral format table."""
    calls = []

    def read_format(**kwargs: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        calls.append(kwargs)
        orders, wlMin, wlMax = zip(*FORMAT_ROWS, strict=True)
        return np.array(orders), np.array(wlMin), np.array(wlMax)

    monkeypatch.setattr(
        subtractSkyModule,
        "twoD_disp_map_image_to_dataframe",
        lambda **_: (MAP_TABLE.copy(), np.zeros(FRAME_SHAPE, dtype=bool)),
    )
    monkeypatch.setattr(subtractSkyModule, "read_spectral_format", read_format)
    monkeypatch.setattr(subtractSkyModule, "quicklook_image", lambda **_: None)
    monkeypatch.setattr(subtractSkyModule, "filenamer", lambda **_: "SYNTHETIC.fits")
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: (str(tmp_path / "qc"), str(tmp_path / "products")))
    return calls


def _frame() -> CCDData:
    header = instrument_header(arm="VIS", overrides={"ESO INS VISE NAME": "SLIT5.0"})
    return CCDData(
        np.full(FRAME_SHAPE, 10.0),
        unit=u.electron,
        mask=np.zeros(FRAME_SHAPE, dtype=bool),
        uncertainty=StdDevUncertainty(np.full(FRAME_SHAPE, 2.0)),
        meta=header,
    )


def _construct(log: Any, **kwargs: Any) -> subtract_sky:
    return subtract_sky(
        log=log,
        settings={"instrument": "soxs"},
        recipeSettings={
            "sky-subtraction": {
                "bspline_order": 3,
                "clip-slit-edge-fraction": 0.1,
                "aggressive_object_masking": False,
                # THE FIT STAGES ARE STUBBED, SO THE STEPS THAT READ THEIR CLIPPING COLUMNS ARE OFF
                "object_wing_correction": False,
                "sky_model_qc_plot": False,
                "sky_error_inflation": False,
            }
        },
        objectFrame=_frame(),
        twoDMap="two-d-map.fits",
        qcTable=pd.DataFrame(),
        productsTable=pd.DataFrame(),
        **kwargs,
    )


def _map_pixels(subtractor: subtract_sky) -> set[tuple[int, int]]:
    return set(zip(subtractor.mapDF["y"].tolist(), subtractor.mapDF["x"].tolist(), strict=True))


def _stub_fit_stages(subtractor: subtract_sky) -> list[pd.DataFrame]:
    """Make the fit stages return their pixels with a fixed sky, and record the pixels the b-spline fit is given."""
    fitted = []

    def fit(frame: pd.DataFrame) -> tuple[Any, ...]:
        fitted.append(frame)
        return frame.assign(error=2.0), (None, None, 3), np.array([500.0]), np.array([1.0, 2.0]), 0.5

    subtractor.get_over_sampled_sky_from_order = lambda frame, **_: frame.assign(
        sky_model=SKY_MODEL, sky_subtracted_flux=10.0 - SKY_MODEL
    )
    subtractor.clip_object_slit_positions = lambda orders, **_: orders
    subtractor.fit_bspline_curve_to_sky = fit
    return fitted


def test_pixels_outside_their_order_window_are_dropped_from_the_map(log: Any, stubbed_collaborators: list) -> None:
    # ACT
    subtractor = _construct(log)

    # ASSERT
    assert _map_pixels(subtractor) == INSIDE_PIXELS


def test_the_window_is_read_from_wlmin_and_wlmax_not_the_full_order_range(
    log: Any, stubbed_collaborators: list
) -> None:
    # ACT
    _construct(log)

    # ASSERT
    assert len(stubbed_collaborators) == 1
    assert stubbed_collaborators[0]["extended"] is False
    assert stubbed_collaborators[0]["arm"] == "VIS"


def test_an_order_missing_from_the_format_table_keeps_every_pixel(log: Any, stubbed_collaborators: list) -> None:
    # ACT
    subtractor = _construct(log)

    # ASSERT
    assert len(subtractor.mapDF.loc[subtractor.mapDF["order"] == 7]) == 4


def test_pixels_outside_their_order_window_do_not_enter_the_sky_fit(log: Any, stubbed_collaborators: list) -> None:
    # ARRANGE
    subtractor = _construct(log)
    fitted = _stub_fit_stages(subtractor)

    # ACT
    subtractor.subtract()

    # ASSERT
    fittedPixels = {(y, x) for frame in fitted for y, x in zip(frame["y"], frame["x"], strict=True)}
    assert fittedPixels == INSIDE_PIXELS
    for frame in fitted:
        order = int(frame["order"].iloc[0])
        limits = FORMAT_WINDOWS.get(order, (-np.inf, np.inf))
        assert frame["wavelength"].between(*limits).all()


def test_pixels_outside_their_order_window_are_zero_and_flagged_in_skymodel_and_skysub(
    log: Any, stubbed_collaborators: list
) -> None:
    # ARRANGE
    subtractor = _construct(log)
    _stub_fit_stages(subtractor)

    # ACT
    model, subtracted, _, _, _ = subtractor.subtract()

    # ASSERT
    for pixel in OUTSIDE_PIXELS:
        assert model.data[pixel] == 0
        assert subtracted.data[pixel] == 0
        assert model.mask[pixel]
        assert subtracted.mask[pixel]
        assert subtracted.uncertainty.array[pixel] == 2.0
    for pixel in INSIDE_PIXELS:
        assert model.data[pixel] == SKY_MODEL
        assert subtracted.data[pixel] == 10.0 - SKY_MODEL
        assert not model.mask[pixel]
        assert not subtracted.mask[pixel]


def test_the_window_is_applied_after_the_exclude_mask(log: Any, stubbed_collaborators: list) -> None:
    # ARRANGE: ONE EXCLUDED PIXEL INSIDE THE WINDOW, ONE OUTSIDE IT
    excludeMask = np.zeros(FRAME_SHAPE, dtype=bool)
    excludeMask[0, 1] = True
    excludeMask[0, 0] = True

    # ACT
    subtractor = _construct(log, excludeMask=excludeMask)

    # ASSERT
    assert _map_pixels(subtractor) == INSIDE_PIXELS - {(0, 1)}


def test_the_number_of_pixels_left_out_is_logged(log: Any, stubbed_collaborators: list) -> None:
    # ACT
    _construct(log)

    # ASSERT
    assert [message for _, message in log.messages if "3 pixels outside their order's WLMIN-WLMAX" in message]


def test_a_window_that_leaves_out_every_map_pixel_raises(
    log: Any, stubbed_collaborators: list, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.setattr(
        subtractSkyModule,
        "read_spectral_format",
        lambda **_: (np.array([1, 3, 7]), np.array([900.0] * 3), np.array([901.0] * 3)),
    )

    # ACT / ASSERT
    with pytest.raises(ValueError, match="WLMIN-WLMAX"):
        _construct(log)
