"""A real ``image_transformer`` on a linear two-order synthetic dispersion map, for the tests of the 2D spectrum.

The map puts the wavelength axis along x at 0.1 nm per pixel and the slit axis along y, at 0.5 arcsec per pixel in
order 10 and 0.6 in order 11, with the slit centre on detector row 18. Cell edges fall on whole pixel columns. The
trace points of a trace-centred call sit one row above the slit centre, in rows 19 (order 10) and 20 (order 11).
Both orders read the same detector pixels, so a flagged pixel shows in both.
"""

from __future__ import annotations

from collections.abc import Callable
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.base_util import base_util
from soxspipe.commonutils.image_transformer import image_transformer

DETECTOR_ROWS = 36
DETECTOR_COLUMNS = 40
ORDER_COLUMNS = 30
ORDER_START_NM = {10: 500.0, 11: 600.0}
NM_PER_PIXEL = 0.1
ARCSEC_PER_PIXEL = {10: 0.5, 11: 0.6}
TRACE_ROW = 18.0
ZOOM = 5
SLIT_LENGTH_ARCSEC = 12.0
# THE ARM'S DETECTOR PARAMETERS THE TRANSFORMER READS; THE STEP IS NOT THE MEASURED PLATE SCALE ON PURPOSE
DETECTOR_PARAMS = {"slit_length": SLIT_LENGTH_ARCSEC, "slit-step-arcsec": 0.4}
# THE TRACE CENTRES, IN ARCSEC FROM THE SLIT CENTRE, OF A TRACE-CENTRED CALL: ONE DETECTOR ROW UP IN EACH ORDER
TRACE_ARCSEC = {10: 0.5, 11: 0.6}


def trace_map() -> pd.DataFrame:
    """Return the 2D map rows under the trace points of orders 10 and 11 (detector rows 19 and 20)."""
    columns = np.arange(ORDER_COLUMNS)
    return pd.concat(
        [
            pd.DataFrame(
                {
                    "x": columns,
                    "y": int(TRACE_ROW) + 1 + index,
                    "slit_position": TRACE_ARCSEC[order],
                    "wavelength": ORDER_START_NM[order] + NM_PER_PIXEL * columns,
                }
            )
            for index, order in enumerate((10, 11))
        ],
        ignore_index=True,
    )


def trace_pixel_table() -> pd.DataFrame:
    """Return the object-trace points of both orders: the detector columns and rows that ``_trace_map`` describes."""
    columns = np.arange(ORDER_COLUMNS)
    return pd.concat(
        [
            pd.DataFrame({"order": order, "xcoord_centre": columns, "ycoord": int(TRACE_ROW) + 1 + index})
            for index, order in enumerate((10, 11))
        ],
        ignore_index=True,
    )


def frame_arrays(flaggedRow: int = 16) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return a deterministic flux image, variance image and bad-pixel mask on the synthetic detector."""
    flux = np.arange(DETECTOR_ROWS * DETECTOR_COLUMNS, dtype=float).reshape(DETECTOR_ROWS, DETECTOR_COLUMNS) * 0.5 + 3.0
    variance = 1.0 + (np.arange(DETECTOR_COLUMNS)[None, :] % 3) + 0.25 * np.arange(DETECTOR_ROWS)[:, None]
    mask = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    mask[flaggedRow, 5] = True
    return flux, variance, mask


def install_synthetic_map(monkeypatch: pytest.MonkeyPatch, getDetectorParams: Callable[[], dict]) -> None:
    """Patch the dispersion-map reads of ``image_transformer`` so it runs on the synthetic map.

    ``getDetectorParams`` returns the arm's detector parameters when the transformer is built, so a test can
    change them.
    """

    def fake_base_init(transformer, suppliedLog, settings, *, associatedFrame, dispersionMap, twoDMapPath):
        transformer.log = suppliedLog
        transformer.settings = settings
        transformer.dispersionMap = dispersionMap
        transformer.twoDMap = {"WAVELENGTH": SimpleNamespace(data=np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS)))}
        transformer.arm = "NIR"
        transformer.detectorParams = dict(getDetectorParams())
        transformer.axisA, transformer.axisB, transformer.dispersionAxis = "x", "y", "x"
        transformer.mapDF = trace_map()
        transformer.orderNums = np.array([10, 11])
        transformer.amins = np.array([0.0, 0.0])
        transformer.amaxs = np.array([float(ORDER_COLUMNS)] * 2)
        transformer.waveLengthMin = np.array([ORDER_START_NM[10], ORDER_START_NM[11]])
        transformer.waveLengthMax = np.array([ORDER_START_NM[10] + 3.0, ORDER_START_NM[11] + 3.0])

    def fake_geometry(transformer, orderTraces):
        edges = np.arange(ORDER_COLUMNS * ZOOM + 1) * NM_PER_PIXEL / ZOOM - NM_PER_PIXEL / 2
        return [(edges + ORDER_START_NM[trace[0]], ARCSEC_PER_PIXEL[trace[0]]) for trace in orderTraces]

    def fake_corners(transformer, order, wavelengths, slitPositions, chunkRows=None):
        x = (np.asarray(wavelengths) - ORDER_START_NM[order]) / NM_PER_PIXEL
        y = np.asarray(slitPositions) / ARCSEC_PER_PIXEL[order] + TRACE_ROW
        return x.astype(np.float32), y.astype(np.float32)

    monkeypatch.setattr(base_util, "__init__", fake_base_init)
    monkeypatch.setattr(image_transformer, "_read_dispersion_bin_ratio", lambda transformer: (1.0, 1.0))
    monkeypatch.setattr(image_transformer, "_measure_order_trace_geometry", fake_geometry)
    monkeypatch.setattr(image_transformer, "_corner_pixel_positions", fake_corners)


def build_transformer(log: object, **options: object) -> image_transformer:
    """Return a real ``image_transformer`` on the synthetic map, centred on the slit unless ``options`` differ."""
    arguments = {
        "log": log,
        "settings": {},
        "orderPixelTable": pd.DataFrame({"order": [10, 11]}),
        "twoDMapPath": "map.fits",
        "dispersionMap": "coefficients.fits",
        "associatedFrame": object(),
        "fixedSlitCentreArcsec": 0.0,
    }
    if not options.get("fullSlit"):
        arguments["slitHalfLength"] = 3
    arguments.update(options)
    return image_transformer(**arguments)
