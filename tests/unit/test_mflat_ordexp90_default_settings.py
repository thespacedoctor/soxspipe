"""The shipped ``soxs-mflat`` ``ordexp90`` QC ranges are the ones Dave ruled on DY-2318."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit


def _mflat_ranges(arm: str) -> dict[str, list[float]]:
    settings = shipped_settings("soxs_default_settings.yaml")
    return settings["soxs-mflat"][arm]["qc-acceptable-ranges"]


def test_nir_master_flat_accepts_ordexp90_up_to_70000_electrons() -> None:
    # ACT
    ranges = _mflat_ranges("nir")

    # ASSERT
    assert ranges["ordexp90"] == [30000, 70000]


def test_vis_master_flat_ordexp90_range_is_unchanged() -> None:
    # ACT
    ranges = _mflat_ranges("vis")

    # ASSERT
    assert ranges["ordexp90"] == [10000, 150000]
