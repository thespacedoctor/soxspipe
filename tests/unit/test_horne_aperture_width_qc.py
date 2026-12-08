"""The extraction records the width of its aperture when it subtracted a sky model, for BGFLUX (DY-2351)."""

from __future__ import annotations

import importlib
import logging

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData
from astropy.table import Table

from soxspipe.commonutils.background_flux import APERTURE_WIDTH_QC_NAME, aperture_width_px
from soxspipe.commonutils.horne_extraction import extract_single_order
from tests.factories import pipeline_settings, qc_row, response_product_fits, soxs_merge_extractor
from tests.factories.flux_calibration import KEYWORDS, bare_flux_calibration
from tests.factories.transformer_stubs import ClipRejectMappingStub
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit

APERTURE_ROWS = 12
FLAT_SKY = 2.5


def _rows(qc: pd.DataFrame) -> pd.DataFrame:
    if "qc_name" not in qc:
        return qc
    return qc.loc[qc["qc_name"] == APERTURE_WIDTH_QC_NAME]


def _extract(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    *,
    hasSkyModel: bool = True,
    carrySkyCounts: bool = True,
    notFlattened: str = "",
    rowCounts: tuple[int, ...] = (APERTURE_ROWS,),
) -> pd.DataFrame:
    """Run the extraction with one rectified sky image per entry of ``rowCounts`` and return its QC table."""
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    skyImages = [{"fluxSky": np.full((rows, 3), FLAT_SKY)} for rows in rowCounts]

    class SkyTransformer(ClipRejectMappingStub):
        def __init__(self, **kwargs: object) -> None:
            pass

        def cache_image(self, name: str, image: np.ndarray, **kwargs: object) -> None:
            pass

        def get_order_slices(self) -> list[pd.DataFrame]:
            return [pd.DataFrame({"order": [10, 10]}) for _ in rowCounts]

        def get_order_wavelength_ranges(self) -> list[tuple[float, float]]:
            return [(499.0, 503.0) for _ in rowCounts]

        def get_order_rectified(self) -> list[dict[str, np.ndarray]]:
            return skyImages

    monkeypatch.setattr(
        importlib.import_module("soxspipe.commonutils.image_transformer"), "image_transformer", SkyTransformer
    )
    if hasSkyModel:
        extractor.subtractedFrame = CCDData(np.full((2, 3), FLAT_SKY), unit=u.electron)
    extractor.carrySkyCounts = carrySkyCounts
    extractor.notFlattened = notFlattened
    qc, *_ = extractor.extract()
    return qc


def test_the_extraction_records_the_rows_of_the_rectified_sky_as_the_aperture_width(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE, ACT
    qc = _extract(log, monkeypatch)

    # ASSERT
    assert aperture_width_px(qc) == APERTURE_ROWS


def test_the_extraction_raises_when_the_rectified_sky_images_differ_in_row_count(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE, ACT, ASSERT: ONE APERTURE WIDTH CANNOT DESCRIBE ORDERS WITH DIFFERENT ROW COUNTS
    with pytest.raises(ValueError, match=r"10.*12"):
        _extract(log, monkeypatch, rowCounts=(12, 10))


def test_the_extraction_records_no_aperture_width_without_a_sky_model(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE, ACT
    qc = _extract(log, monkeypatch, hasSkyModel=False)

    # ASSERT
    assert _rows(qc).empty


def test_a_nod_or_offset_extraction_records_no_aperture_width(log: object, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE, ACT: THE "SKY" FRAME OF A NOD OR OFFSET EXTRACTION IS THE OTHER POSITION, AND IT CARRIES NO SKY COUNTS
    qc = _extract(log, monkeypatch, carrySkyCounts=False)

    # ASSERT
    assert _rows(qc).empty


def test_the_not_flattened_extraction_records_no_aperture_width(log: object, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE, ACT
    qc = _extract(log, monkeypatch, notFlattened="_NOTFLAT")

    # ASSERT
    assert _rows(qc).empty


def test_a_flat_sky_flows_from_the_extraction_to_bgflux_as_the_sky_times_the_aperture_width(
    tmp_path, log: object
) -> None:
    # ARRANGE: A REAL EXTRACTION OF AN ORDER WHOSE RECTIFIED SKY IS FLAT, THE REAL MERGE, AND THE REAL CALIBRATION
    wavelength = np.array([[504.0, 503.0, 502.0, 501.0, 500.0]] * APERTURE_ROWS)
    images = {
        "bpMask": np.zeros((APERTURE_ROWS, 5), dtype=bool),
        "fluxRaw": np.ones((APERTURE_ROWS, 5)),
        "variance": np.ones((APERTURE_ROWS, 5)),
        "wavelength": wavelength,
        "fluxSky": np.full((APERTURE_ROWS, 5), FLAT_SKY),
    }
    orders = extract_single_order(
        (pd.DataFrame({"order": [10] * 5}), images),
        logging.getLogger("dy2351"),
        slitHalfLength=APERTURE_ROWS / 2,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        boxcarOnly=True,
    ).extractions
    merged, _ = soxs_merge_extractor(log, "NIR").merge_extracted_orders(orders)
    qc = qc_row(
        recipeName="soxs-stare", name=APERTURE_WIDTH_QC_NAME, value=APERTURE_ROWS, unit="px", comment="aperture"
    )
    calibration = bare_flux_calibration(
        log=log,
        settings=pipeline_settings(tmp_path),
        responseFunction=str(response_product_fits(tmp_path / "RESP.fits")),
        extractedSpectrum=merged,
        exptime=10.0,
        airmass=1.0,
        extinctionPath="",
        arm="NIR",
        header=fits.Header({"DATE-OBS": "2024-01-02T03:04:05"}),
        recipeName="soxs-stare",
        sofName="SYNTHETIC",
        productDir=str(tmp_path),
        kw=KEYWORDS.__getitem__,
        qc=qc,
    )

    # ACT
    filePath, _ = calibration.calibrate()

    # ASSERT: A FLAT SKY OF 2.5 e- PER PIXEL OVER 12 PIXELS IS 30 e-, AT A RESPONSE OF 1 AND AN EXPOSURE OF 10 s
    table = Table.read(filePath, hdu=1)
    np.testing.assert_allclose(np.asarray(table["SKY_COUNTS"], dtype=float), FLAT_SKY)
    np.testing.assert_allclose(np.asarray(table["BGFLUX"], dtype=float), 30.0 / 10.0 * 1e-17, rtol=1e-6)
