"""Factory for the headers of the per-arm merged spectra that the joined keywords are made from (DY-2369)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils.fits_headers import hierarch
from soxspipe.commonutils.join_spectra import arm_spectrum, join_spectra, joined_spectrum
from soxspipe.commonutils.joined_keywords import build_joined_keywords
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3 import JOINED_MODE, write_fits_table_to_disk
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, calibrated_arm_spectrum, shipped_join_settings
from tests.factories.settings import pipeline_settings

OBS_ID = 42
TPL_START = "2026-01-02T03:04:05"
PROG_ID = "115.ABCD.001"
TARGET_ALPHA = 123456.789
TARGET_DELTA = -270000.0
VIS_SLIT = "SLIT1.0"
NIR_SLIT = "SLIT5.0JH"
VIS_EXPTIME_S = 1800.0
NIR_EXPTIME_S = 1800.0

# THE CARDS THAT DIFFER BY ARM: THE SLIT CARD, THE WAVELENGTH QUALITY AND THE TIMES
VIS_ARM_CARDS: dict[str, Any] = {
    "ESO SEQ ARM": "VIS",
    "ESO INS VISE NAME": VIS_SLIT,
    "ESO PRO CATG": "SCI_SLIT_FLUX_VIS",
    "FLUXERR": 11.0,
    "EXPTIME": VIS_EXPTIME_S,
    "TEXPTIME": VIS_EXPTIME_S,
    "NCOMBINE": 2,
    "MJD-OBS": 61000.1,
    "MJD-END": 61000.1 + VIS_EXPTIME_S / 86400.0,
    "SPEC_RES": 5400,
    "LAMRMS": 0.004,
    "LAMNLIN": 100,
    "SPEC_ERR": 0.004 / 100**0.5,
    "SPEC_SYE": 0.002,
    "ESO QC VRAD BARYCOR": -23.94,
    "ESO QC VRAD HELICOR": -23.96,
    "PROV1": "SOXS.2026-01-02T03:04:05.678",
    "PROV2": "SOXS.2026-01-02T03:14:05.678",
    "ESO PRO REC1 RAW1 NAME": "SOXS.2026-01-02T03:04:05.678.fits",
    "ESO PRO REC1 RAW1 CATG": "SCI_SLIT_FLUX_VIS",
    "ESO PRO REC1 RAW2 NAME": "SOXS.2026-01-02T03:14:05.678.fits",
    "ESO PRO REC1 RAW2 CATG": "SCI_SLIT_FLUX_VIS",
}
NIR_ARM_CARDS: dict[str, Any] = {
    "ESO SEQ ARM": "NIR",
    "ESO INS NISE NAME": NIR_SLIT,
    "ESO PRO CATG": "SCI_SLIT_FLUX_NIR",
    "FLUXERR": 8.0,
    "EXPTIME": NIR_EXPTIME_S,
    "TEXPTIME": NIR_EXPTIME_S,
    "NCOMBINE": 2,
    "MJD-OBS": 61000.1005,
    "MJD-END": 61000.1005 + NIR_EXPTIME_S / 86400.0,
    "SPEC_RES": 4000,
    "LAMRMS": 0.006,
    "LAMNLIN": 300,
    "SPEC_ERR": 0.006 / 300**0.5,
    "SPEC_SYE": 0.005,
    "ESO QC VRAD BARYCOR": -23.90,
    "ESO QC VRAD HELICOR": -23.92,
    "PROV1": "SOXS.2026-01-02T03:04:16.678",
    "PROV2": "SOXS.2026-01-02T03:14:16.678",
    "ESO PRO REC1 RAW1 NAME": "SOXS.2026-01-02T03:04:16.678.fits",
    "ESO PRO REC1 RAW1 CATG": "SCI_SLIT_FLUX_NIR",
    "ESO PRO REC1 RAW2 NAME": "SOXS.2026-01-02T03:14:16.678.fits",
    "ESO PRO REC1 RAW2 CATG": "SCI_SLIT_FLUX_NIR",
}

# THE CARDS BOTH ARMS SHARE, AS THE PER-ARM MERGED SPECTRA WRITE THEM
SHARED_CARDS: dict[str, Any] = {
    "TELESCOP": "ESO-NTT",
    "INSTRUME": "SOXS",
    "OBJECT": "SYNTHETIC TARGET",
    "RA": 150.1,
    "DEC": -27.5,
    "RADESYS": "FK5",
    "EQUINOX": 2000.0,
    "SPECSYS": "BARYCENT",
    "FLUXCAL": "ABSOLUTE",
    "TOT_FLUX": False,
    "OBID1": OBS_ID,
    "PROG_ID": PROG_ID,
    "ESO OBS ID": OBS_ID,
    "ESO OBS PROG ID": PROG_ID,
    "ESO OBS TARG NAME": "SYNTHETIC TARGET",
    "ESO TPL ID": "SOXS_gen_sci_stare",
    "ESO TPL START": TPL_START,
    "ESO TEL TARG ALPHA": TARGET_ALPHA,
    "ESO TEL TARG DELTA": TARGET_DELTA,
    "ESO DET NDIT": 2,
    "ESO QC RON": 3.2,
}


def arm_product_header(arm: str = "VIS", **overrides: Any) -> fits.Header:
    """Return the primary header of the merged spectrum of one arm, as the arm's recipe leaves it.

    A card given as ``None`` is left out. Any other override changes or adds a card.
    """
    armCards = VIS_ARM_CARDS if arm == "VIS" else NIR_ARM_CARDS
    cards = {**SHARED_CARDS, **armCards, **overrides}
    return fits.Header({hierarch(keyword): value for keyword, value in cards.items() if value is not None})


def joined_pair(**scaleFluxes: float) -> joined_spectrum:
    """Return the real join of a synthetic UV-VIS and NIR spectrum, with the NIR flux half the UV-VIS flux."""
    visFlux = scaleFluxes.get("visFlux", 100.0)
    nirFlux = scaleFluxes.get("nirFlux", 50.0)
    vis = arm_spectrum(calibrated_arm_spectrum(700.0, 900.0, VIS_STEP_KMS, visFlux), "VIS", VIS_STEP_KMS, VIS_EXPTIME_S)
    nir = arm_spectrum(
        calibrated_arm_spectrum(780.0, 1000.0, NIR_STEP_KMS, nirFlux), "NIR", NIR_STEP_KMS, NIR_EXPTIME_S
    )
    return join_spectra(vis, nir, shipped_join_settings())


JOINED_NAME = "SOXS_20260102T030405_STARE_ph3.fits"
VIS_PRODUCT_NAME = "SOXS_VIS_stare_SPECTRUM.fits"
NIR_PRODUCT_NAME = "SOXS_NIR_stare_SPECTRUM.fits"


def arm_product_file(destination: Path, arm: str, **overrides: Any) -> Path:
    """Write the header of an arm's merged spectrum as the primary header of a FITS file, for the cross-file checks."""
    fits.PrimaryHDU(header=arm_product_header(arm, **overrides)).writeto(destination, overwrite=True)
    return destination


def joined_product_file(
    destination: Path,
    log: object,
    *,
    visOverrides: dict[str, Any] | None = None,
    nirOverrides: dict[str, Any] | None = None,
) -> Path:
    """Write a joined spectrum through the real Phase 3 writer in the joined mode, with the keywords of the join.

    The table holds one row for each bin, as the join gives it. The one-row projection is not part of this ticket, so
    the table and extension cards that it writes are not here.
    """
    joined = joined_pair()
    keywords = build_joined_keywords(
        arm_product_header("VIS", **(visOverrides or {})),
        arm_product_header("NIR", **(nirOverrides or {})),
        joined,
        keyword_lookup(log=log, settings={"instrument": "soxs"}).get,
    )
    table = Table.from_pandas(joined.table)
    table.meta.update({keyword: value for keyword, value, _ in keywords.extension})
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(destination.parent),
        header=keywords.header,
        tables=[table],
        filePath=destination,
        qc=keywords.qc,
        phase3=JOINED_MODE,
        extname="SPECTRUM",
    )
    return destination


def merged_spectrum_file(destination: Path, arm: str, *, hasBackgroundCounts: bool = False, **overrides: Any) -> Path:
    """Write a flux-calibrated merged spectrum of one arm, as the arm's recipe leaves it: its header and its table.

    The table is the real calibrated arm spectrum of the join tests, with ``BGFLUX`` and ``BGFLUX_COUNTS`` when
    ``hasBackgroundCounts``. A header card given as ``None`` is left out.
    """
    firstNm, lastNm, stepKms = (700.0, 900.0, VIS_STEP_KMS) if arm == "VIS" else (780.0, 1000.0, NIR_STEP_KMS)
    flux = 100.0 if arm == "VIS" else 50.0
    header = arm_product_header(arm, **{"ESO DET BINY": 1, **overrides})
    spectrum = calibrated_arm_spectrum(
        firstNm, lastNm, stepKms, flux, hasBackground=hasBackgroundCounts, hasBackgroundCounts=hasBackgroundCounts
    )
    table = Table.from_pandas(spectrum)
    fits.HDUList([fits.PrimaryHDU(header=header), fits.table_to_hdu(table)]).writeto(destination, overwrite=True)
    return destination
