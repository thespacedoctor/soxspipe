"""Contracts for the X-Shooter sky-line isolated flag build (DY-2725) and pins on the shipped sky-line tables."""

from __future__ import annotations

import hashlib
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils.toolkit import SKYLINE_RESOLVING_POWER, skyline_blend_widths
from tests.unit._tools_loader import load_tool

pytestmark = pytest.mark.unit

build_tool = load_tool("build_xsh_skyline_isolated_flag")

STATIC_DIR = Path(__file__).resolve().parents[2] / "soxspipe" / "resources" / "static_calibrations"
XSH_TABLE = STATIC_DIR / "xsh" / "skylines.fits"
SOXS_TABLE = STATIC_DIR / "soxs" / "skylines.fits"
# THE SOXS TABLE AS IT WAS BEFORE DY-2725; DY-2725 MUST NOT CHANGE IT
SOXS_TABLE_SHA256 = "60cdf9aa412fdca70d247d5f499bfc5aa8e81180b785f7e8fdd388dec1a2e2ce"
# ARM RANGES OF THE SHIPPED X-SHOOTER SPECTRAL FORMAT TABLES (nm)
ARM_RANGES = {"VIS": (533.657837, 1020.0), "NIR": (994.0, 2479.0)}


def _read_table(path: Path) -> pd.DataFrame:
    with warnings.catch_warnings():
        # THE FLUX UNIT `rel-flux` IS NOT A FITS UNIT
        warnings.simplefilter("ignore")
        return Table.read(path, hdu=1).to_pandas()


def _pair(centreNm: float) -> pd.DataFrame:
    # TWO COMPARABLE LINES 0.25 NM APART: RESOLVED AND ISOLATED AT VIS R, BLENDED NEIGHBOURS AT NIR R
    return pd.DataFrame({"WAVELENGTH": [centreNm, centreNm + 0.25], "FLUX": [20.0, 25.0]})


@pytest.mark.parametrize(
    ("centreNm", "expected"),
    [
        (700.0, [True, True]),
        (1500.0, [False, False]),
        # IN THE OVERLAP A LINE IS FLAGGED ONLY WHEN BOTH ARMS FLAG IT
        (1005.0, [False, False]),
    ],
)
def test_each_arm_applies_its_own_scaled_widths(centreNm: float, expected: list[bool]) -> None:
    # ARRANGE
    catalogue = _pair(centreNm)

    # ACT
    isIsolated = build_tool.build_isolated_flags(catalogue, ARM_RANGES)

    # ASSERT
    assert isIsolated.tolist() == expected


def test_the_widths_scale_by_the_soxs_to_xshooter_resolving_power_ratio() -> None:
    # ACT
    visWidths = skyline_blend_widths("xsh", "VIS")
    nirWidths = skyline_blend_widths("xsh", "NIR")

    # ASSERT
    # VIS: 4770 / 8900, NIR: 6147 / 5600, TIMES THE 0.1 NM MERGE GAP AND THE 0.35 NM ISOLATION RADIUS
    assert visWidths == pytest.approx((0.053596, 0.187584), abs=1e-6)
    assert nirWidths == pytest.approx((0.109768, 0.384188), abs=1e-6)


def test_the_arm_ranges_come_from_the_shipped_spectral_format_tables() -> None:
    # ACT
    armRanges = build_tool.arm_ranges(STATIC_DIR / "xsh")

    # ASSERT
    assert armRanges["VIS"] == pytest.approx(ARM_RANGES["VIS"])
    assert armRanges["NIR"] == pytest.approx(ARM_RANGES["NIR"])


def test_a_line_outside_both_arms_is_not_flagged() -> None:
    # ARRANGE
    catalogue = pd.DataFrame({"WAVELENGTH": [400.0, 2600.0], "FLUX": [50.0, 50.0]})

    # ACT
    isIsolated = build_tool.build_isolated_flags(catalogue, ARM_RANGES)

    # ASSERT
    assert isIsolated.tolist() == [False, False]


def test_the_written_table_keeps_its_schema_and_records_the_rule(tmp_path: Path) -> None:
    # ARRANGE
    outPath = tmp_path / "skylines.fits"

    # ACT
    counts = build_tool.write_table(XSH_TABLE, outPath, STATIC_DIR / "xsh", "2026-12-10")

    # ASSERT
    with fits.open(XSH_TABLE) as before, fits.open(outPath) as after:
        assert after[1].columns.names == before[1].columns.names
        assert after[1].columns.formats == before[1].columns.formats
        assert np.array_equal(after[1].data["WAVELENGTH"], before[1].data["WAVELENGTH"])
        assert np.array_equal(after[1].data["FLUX"], before[1].data["FLUX"])
        header = after[1].header
        assert header["ISODATE"] == "2026-12-10"
        assert header["ISOSCRPT"] == "tools/build_xsh_skyline_isolated_flag.py"
        assert (header["RXSHVIS"], header["RXSHNIR"]) == (8900, 5600)
        assert (header["RSOXVIS"], header["RSOXNIR"]) == (4770, 6147)
        assert (header["NISOVIS"], header["NISONIR"]) == (counts["VIS"], counts["NIR"])
        # THE TOPCAT COLUMN NOTE `Expression: 0` IS REPLACED, NOT KEPT BESIDE THE NEW ONE
        tcommCards = [card for card in header.cards if card.keyword.startswith("TCOMM3")]
        assert [(card.keyword, card.value) for card in tcommCards] == [
            ("TCOMM3", "1 = isolated sky line; rule in ISOMETH")
        ]


def test_rebuilding_a_copy_in_place_reproduces_the_shipped_table(tmp_path: Path) -> None:
    # ARRANGE
    copyPath = tmp_path / "skylines.fits"
    copyPath.write_bytes(XSH_TABLE.read_bytes())

    # ACT
    exitCode = build_tool.main(["--table", str(copyPath), "--date", "2026-12-10"])

    # ASSERT
    # DATA AND CARDS, NOT BYTES, SO A CHANGE IN HOW ASTROPY LAYS OUT A HEADER DOES NOT FAIL THE TEST
    assert exitCode == 0
    with fits.open(XSH_TABLE) as shipped, fits.open(copyPath) as rebuilt:
        assert np.array_equal(rebuilt[1].data, shipped[1].data)
        assert [(card.keyword, card.value) for card in rebuilt[1].header.cards] == [
            (card.keyword, card.value) for card in shipped[1].header.cards
        ]


def test_the_shipped_xshooter_flags_match_a_rebuild_and_pin_the_arm_counts() -> None:
    # ARRANGE
    shipped = _read_table(XSH_TABLE)

    # ACT
    rebuilt = build_tool.build_isolated_flags(shipped, build_tool.arm_ranges(STATIC_DIR / "xsh"))

    # ASSERT
    isShipped = shipped["isolated"].to_numpy().astype(bool)
    assert np.array_equal(isShipped, rebuilt)
    wavelengths = shipped["WAVELENGTH"].to_numpy()
    isVis = (wavelengths >= ARM_RANGES["VIS"][0]) & (wavelengths <= ARM_RANGES["VIS"][1])
    isNir = (wavelengths >= ARM_RANGES["NIR"][0]) & (wavelengths <= ARM_RANGES["NIR"][1])
    assert (int(isShipped[isVis].sum()), int(isVis.sum())) == (143, 308)
    assert (int(isShipped[isNir].sum()), int(isNir.sum())) == (440, 523)


def test_the_shipped_xshooter_table_was_built_with_the_packaged_resolving_powers() -> None:
    # ACT
    header = fits.getheader(XSH_TABLE, ext=1)

    # ASSERT
    # WHEN THIS FAILS, REBUILD THE TABLE WITH tools/build_xsh_skyline_isolated_flag.py
    assert {"VIS": header["RSOXVIS"], "NIR": header["RSOXNIR"]} == SKYLINE_RESOLVING_POWER["soxs"]
    assert {"VIS": header["RXSHVIS"], "NIR": header["RXSHNIR"]} == SKYLINE_RESOLVING_POWER["xsh"]


def test_the_soxs_sky_line_table_is_unchanged() -> None:
    # ACT
    digest = hashlib.sha256(SOXS_TABLE.read_bytes()).hexdigest()

    # ASSERT
    assert digest == SOXS_TABLE_SHA256
