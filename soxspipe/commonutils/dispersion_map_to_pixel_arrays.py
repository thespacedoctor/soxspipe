#!/usr/bin/env python
"""
*use a first-guess dispersion map to convert wavelengths to pixels*

Author
: David Young

Date Created
: April 15, 2021
"""

import os
from functools import lru_cache
from os.path import expanduser
from types import MappingProxyType
from typing import NamedTuple

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, instrument_identifier
from soxspipe.commonutils.polynomials import chebyshev_order_wavelength_polynomials
from soxspipe.commonutils.wavelength_ramp import polynomial_wavelengths_nm, ramps_from_header

os.environ["TERM"] = "vt100"

# THE (RESOLVED PATH, MTIME) OF EACH SOXS NIR SPATIAL SOLUTION WHOSE MISSING WAVELENGTH RAMPS WERE LOGGED (DY-2473)
_ABSENT_RAMPS_LOGGED = set()


@lru_cache(maxsize=32)
def _read_dispersion_map_axes(resolvedPath, mtime):
    """*parse a dispersion-map FITS file's per-axis polynomial degrees and flat coefficient list, cached per (resolved path, mtime)*

    **Key Arguments:**

    - ``resolvedPath`` -- the fully resolved (realpath) path to the dispersion-map FITS file
    - ``mtime`` -- the file's last-modified time (cache is keyed on this so it self-invalidates if the file changes)

    **Return:**

    - ``axesData`` -- dictionary keyed by axis ("x"/"y") of {"orderDeg", "wavelengthDeg", "slitDeg", "coeff"}

    **Usage:**

    ```python
    axesData = _read_dispersion_map_axes(resolvedPath, mtime)
    ```
    """
    import math

    from astropy.table import Table

    dat = Table.read(resolvedPath, format="fits")
    tableData = dat.to_pandas()

    axesData = {}
    for index, row in tableData.iterrows():
        axis = row["axis"].decode("utf-8")
        axesData[axis] = {
            "orderDeg": int(row["order_deg"]),
            "wavelengthDeg": int(row["wavelength_deg"]),
            "slitDeg": int(row["slit_deg"]),
            "coeff": tuple(
                float(v)
                for k, v in row.items()
                if k not in ["axis", "order_deg", "wavelength_deg", "slit_deg"] and not math.isnan(v)
            ),
        }
    return axesData


def read_dispersion_map_axes(dispersionMapPath):
    """*read a dispersion map's per-axis polynomial data, cached per resolved path and modification time*

    **Key Arguments:**

    - ``dispersionMapPath`` -- path to the dispersion-map FITS file (``~`` is expanded)

    **Return:**

    - ``axesData`` -- dictionary keyed by axis ("x"/"y") of {"orderDeg", "wavelengthDeg", "slitDeg", "coeff"}

    A missing or non-FITS file raises ``OSError`` and a file holding no table raises ``ValueError``.
    """
    return _read_dispersion_map_axes(*_resolved_path_and_mtime(dispersionMapPath))


def _resolved_path_and_mtime(dispersionMapPath):
    """*the cache key of a dispersion map: its resolved path (``~`` expanded) and modification time*"""
    resolvedPath = os.path.realpath(expanduser(dispersionMapPath))
    return resolvedPath, os.path.getmtime(resolvedPath)


class _map_ramps(NamedTuple):
    """The wavelength ramps of a dispersion map, and whether it is a map that should carry them."""

    ramps: MappingProxyType
    isSoxsNirSpatialSolution: bool


@lru_cache(maxsize=32)
def _read_wavelength_ramps(resolvedPath, mtime):
    """*read the wavelength ramps from a dispersion-map FITS file's primary header, cached per (resolved path, mtime)*

    **Key Arguments:**

    - ``resolvedPath`` -- the fully resolved (realpath) path to the dispersion-map FITS file
    - ``mtime`` -- the file's last-modified time (cache is keyed on this so it self-invalidates if the file changes)

    **Return:**

    - ``mapRamps`` -- the read-only ``{order: order_end_ramp}`` mapping, empty for a map that carries none, and
      whether the header says the map is a SOXS NIR spatial solution (DY-2473)

    **Usage:**

    ```python
    mapRamps = _read_wavelength_ramps(resolvedPath, mtime)
    ```
    """
    from astropy.io import fits

    header = fits.getheader(resolvedPath, 0)
    rawInstrument = header.get("INSTRUME")
    isSoxsNirSpatialSolution = (
        rawInstrument is not None
        and instrument_identifier(rawInstrument) == SOXS_INSTRUMENT
        and str(header.get("ESO SEQ ARM", "")).upper() == "NIR"
        and "MULTI-PINHOLE" in str(header.get("ESO PRO TECH", "")).upper()
    )
    return _map_ramps(MappingProxyType(ramps_from_header(header)), isSoxsNirSpatialSolution)


def read_wavelength_ramps(dispersionMapPath):
    """*read a dispersion map's wavelength ramps, cached per resolved path and modification time*

    **Key Arguments:**

    - ``dispersionMapPath`` -- path to the dispersion-map FITS file (``~`` is expanded)

    **Return:**

    - ``ramps`` -- the read-only ``{order: order_end_ramp}`` mapping, empty for a map that carries none

    **Usage:**

    ```python
    ramps = read_wavelength_ramps(dispersionMapPath)
    ```
    """
    return _read_wavelength_ramps(*_resolved_path_and_mtime(dispersionMapPath)).ramps


def _ramps_of_map(log, dispersionMapPath):
    """*the wavelength ramps of a map, logging once per map when a SOXS NIR spatial solution has none*

    **Key Arguments:**

    - ``log`` -- logger
    - ``dispersionMapPath`` -- path to the dispersion-map FITS file

    **Return:**

    - ``ramps`` -- the read-only ``{order: order_end_ramp}`` mapping

    **Usage:**

    ```python
    ramps = _ramps_of_map(log, dispersionMapPath)
    ```
    """
    key = _resolved_path_and_mtime(dispersionMapPath)
    mapRamps = _read_wavelength_ramps(*key)
    if not mapRamps.ramps and mapRamps.isSoxsNirSpatialSolution and key not in _ABSENT_RAMPS_LOGGED:
        _ABSENT_RAMPS_LOGGED.add(key)
        log.info(
            f"the NIR spatial solution `{key[0]}` has no order-end wavelength ramps: it was built before DY-2473 "
            "or with the ramps switched off, so the red ends of orders 13 and 14 keep the polynomial wavelengths"
        )
    return mapRamps.ramps


def dispersion_map_to_pixel_arrays(
    log,
    dispersionMapPath,
    orderPixelTable,
    removeOffDetectorLocation=True,
    trimColumns=False,
):
    """*Use a dispersion solution to convert wavelength, slit-position and echelle order
    numbers to X,Y pixel positions.*

    Return a line-list with x,y fits given a first guess dispersion map.*

    **Key Arguments:**

    - ``log`` -- logger
    - ``dispersionMapPath`` -- path to the dispersion map
    - ``orderPixelTable`` -- a data-frame including 'order', 'wavelength' and 'slit_pos' columns
    - ``removeOffDetectorLocation`` -- if data points are found to lie off the detector plane then remove
      them from the results. Default *True*
    - ``trimColumns`` -- if True, only return the specified columns. Default *False*

    **Return:**

    - ``orderPixelTable`` -- the input data-frame with ``fit_x``/``fit_y`` pixel columns added, filtered
      and/or trimmed per the arguments above

    **Usage:**

    ```python
    from soxspipe.commonutils import dispersion_map_to_pixel_arrays
    myDict = {
        "order": [11, 11, 11],
        "wavelength": [850.3, 894.3, 983.2],
        "slit_position": [0, 0, 0]
    }
    orderPixelTable = pd.DataFrame(myDict)
    orderPixelTable = dispersion_map_to_pixel_arrays(
        log=log,
        dispersionMapPath="/path/to/map.csv",
        orderPixelTable=orderPixelTable
    )
    ```
    """
    log.debug("starting the ``dispersion_map_to_pixel_arrays`` function")

    import numpy as np

    # READ THE FILE (CACHED PER RESOLVED PATH + MTIME SO REPEATED CALLS
    # AGAINST THE SAME MAP SKIP DISK I/O AND RE-PARSING)
    axesData = read_dispersion_map_axes(dispersionMapPath)
    coeff, poly = _load_axis_polynomials(log, axesData)
    polynomialInput = _with_ramp_removed(orderPixelTable, _ramps_of_map(log, dispersionMapPath))

    # CONVERT THE ORDER-SORTED WAVELENGTH ARRAYS INTO ARRAYS OF PIXEL TUPLES
    orderPixelTable["fit_x"] = poly["x"](polynomialInput, *coeff["x"])
    orderPixelTable["fit_y"] = poly["y"](polynomialInput, *coeff["y"])

    orderPixelTable["fit_x"] = orderPixelTable["fit_x"].astype(np.float32)
    orderPixelTable["fit_y"] = orderPixelTable["fit_y"].astype(np.float32)

    orderPixelTable = _filter_and_trim_pixel_table(orderPixelTable, removeOffDetectorLocation, trimColumns)

    log.debug("completed the ``dispersion_map_to_pixel_arrays`` function")
    return orderPixelTable


def _with_ramp_removed(orderPixelTable, ramps):
    """*the table the polynomials are evaluated on: the true wavelengths with the map's wavelength ramps taken off*

    **Key Arguments:**

    - ``orderPixelTable`` -- a data-frame including 'order', 'wavelength' and 'slit_position' columns
    - ``ramps`` -- ``{order: order_end_ramp}`` of the map. With none, the table itself is returned

    **Return:**

    - ``polynomialInput`` -- a table with the three columns the polynomials read. The caller's table is not changed

    **Usage:**

    ```python
    polynomialInput = _with_ramp_removed(orderPixelTable, ramps)
    ```
    """
    if not ramps:
        return orderPixelTable

    import pandas as pd

    return pd.DataFrame(
        {
            "order": orderPixelTable["order"].to_numpy(),
            "wavelength": polynomial_wavelengths_nm(
                orderPixelTable["order"].to_numpy(), orderPixelTable["wavelength"].to_numpy(dtype=float), ramps
            ),
            "slit_position": orderPixelTable["slit_position"].to_numpy(),
        },
        index=orderPixelTable.index,
    )


def _load_axis_polynomials(log, axesData):
    """*build per-axis coefficient tuples and fitted polynomial callables from parsed dispersion-map axis data*

    **Key Arguments:**

    - ``log`` -- logger
    - ``axesData`` -- dictionary keyed by axis ("x"/"y") of {"orderDeg", "wavelengthDeg", "slitDeg", "coeff"},
      as returned by ``_read_dispersion_map_axes``

    **Return:**

    - ``coeff`` -- dictionary keyed by axis of the flat coefficient tuple
    - ``poly`` -- dictionary keyed by axis of the fitted polynomial callable

    **Usage:**

    ```python
    coeff, poly = _load_axis_polynomials(log, axesData)
    ```
    """
    coeff = {}
    poly = {}
    for axis in ("x", "y"):
        d = axesData[axis]
        coeff[axis] = d["coeff"]
        poly[axis] = chebyshev_order_wavelength_polynomials(
            log=log,
            orderDeg=d["orderDeg"],
            wavelengthDeg=d["wavelengthDeg"],
            slitDeg=d["slitDeg"],
            exponentsIncluded=False,
            axis=axis,
        ).poly
    return coeff, poly


def _filter_and_trim_pixel_table(orderPixelTable, removeOffDetectorLocation, trimColumns):
    """*remove off-detector rows and/or trim to the reporting columns*

    **Key Arguments:**

    - ``orderPixelTable`` -- the data-frame with fitted ``fit_x``/``fit_y`` columns already added
    - ``removeOffDetectorLocation`` -- if data points are found to lie off the detector plane then remove
      them from the results
    - ``trimColumns`` -- if True, only return the specified columns

    **Return:**

    - ``orderPixelTable`` -- the filtered and/or trimmed data-frame

    **Usage:**

    ```python
    orderPixelTable = _filter_and_trim_pixel_table(orderPixelTable, removeOffDetectorLocation, trimColumns)
    ```
    """
    if removeOffDetectorLocation:
        # FILTER DATA FRAME
        # FIRST CREATE THE MASK
        mask = (orderPixelTable["fit_x"] > 0) & (orderPixelTable["fit_y"] > 0)
        orderPixelTable = orderPixelTable.loc[mask]

    if trimColumns:
        orderPixelTable = orderPixelTable[["order", "wavelength", "slit_position", "fit_x", "fit_y"]]

    return orderPixelTable


def default_coefficients(orderDeg, wavelengthDeg, slitDeg):
    """*build unit-valued fallback coefficient arrays sized for the given polynomial degrees*

    **Key Arguments:**

    - ``orderDeg`` -- the order deg, or a list of per-axis order degs
    - ``wavelengthDeg`` -- wavelength degree, or a list of per-axis wavelength degrees
    - ``slitDeg`` -- slit degree, or a list of per-axis slit degrees

    **Return:**

    - ``coeff`` -- dictionary keyed by axis ("x"/"y") of an array of ones sized for that axis's polynomial

    **Usage:**

    ```python
    coeff = default_coefficients(orderDeg, wavelengthDeg, slitDeg)
    ```
    """
    import numpy as np

    coeff = {}
    if isinstance(orderDeg, list):
        coeff["x"] = np.ones(
            (orderDeg[0] + 1) * (wavelengthDeg[0] + 1) * (slitDeg[0] + 1),
            dtype=float,
        )
        coeff["y"] = np.ones(
            (orderDeg[1] + 1) * (wavelengthDeg[1] + 1) * (slitDeg[1] + 1),
            dtype=float,
        )
    else:
        coeff["x"] = np.ones((orderDeg + 1) * (wavelengthDeg + 1) * (slitDeg + 1), dtype=float)
        coeff["y"] = np.ones((orderDeg + 1) * (wavelengthDeg + 1) * (slitDeg + 1), dtype=float)
    return coeff
