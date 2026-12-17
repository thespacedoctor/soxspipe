"""The shipped ``soxs-disp-solution`` ``detlines-frac`` QC ranges are the ones Dave ruled on DY-2207 and DY-2722."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit


def _disp_solution_ranges(arm: str) -> dict[str, list[float]]:
    settings = shipped_settings("soxs_default_settings.yaml")
    return settings["soxs-disp-solution"][arm]["qc-acceptable-ranges"]


def test_nir_dispersion_solution_accepts_detlines_frac_down_to_0_78() -> None:
    # ACT
    ranges = _disp_solution_ranges("nir")

    # ASSERT
    assert ranges["detlines-frac"] == [0.78, 1.01]


def test_vis_dispersion_solution_detlines_frac_range_is_unchanged() -> None:
    # ACT
    ranges = _disp_solution_ranges("vis")

    # ASSERT
    assert ranges["detlines-frac"] == [0.9, 1.01]
