"""The order joins of an extraction are saved as QC rows, and read back from the spectrum header (DY-2744).

The rows are written by ``add_snr_efficiency_qcs`` and reach the header as ``ESO QC ORDER JOIN WAVE <red>-<blue>`` cards
through ``add_qc_to_header``. ``order_joins_from_header`` reads them back, so the join recipe can mark the joins on the
preview of a Phase 3 product.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from matplotlib.figure import Figure

from soxspipe.commonutils import toolkit
from soxspipe.commonutils.phase3 import add_qc_to_header

pytestmark = pytest.mark.unit

RECIPE = "soxs-stare"
OBS_DATE = "2024-01-02T03:04:05"
JOIN_PREFIX = "ESO QC ORDER JOIN WAVE"


def _spectrum() -> pd.DataFrame:
    return pd.DataFrame({"WAVE": [400.0, 450.0, 550.0, 600.0], "SNR": [10.0, 20.0, 30.0, 40.0]})


def _join_rows(log: object, joins: dict[str, float] | None, arm: str = "VIS") -> pd.DataFrame:
    """The QC rows of the order joins that ``add_snr_efficiency_qcs`` adds, and nothing else."""
    qc = toolkit.add_snr_efficiency_qcs(log, _spectrum(), pd.DataFrame(), joins, RECIPE, OBS_DATE, arm)
    return qc[qc["qc_name"].str.startswith("ORDER JOIN WAVE")] if "qc_name" in qc.columns else qc


def test_each_order_join_gets_a_qc_row_with_the_wavelength_in_nm_from_the_blue_end_to_the_red_end(log: object) -> None:
    # ARRANGE, ACT
    rows = _join_rows(log, {"4-1": 650.0, "1-3": 550.0})

    # ASSERT
    assert rows["qc_name"].tolist() == ["ORDER JOIN WAVE 1-3", "ORDER JOIN WAVE 4-1"]
    assert rows["qc_value"].tolist() == [550.0, 650.0]
    assert rows["qc_unit"].tolist() == ["nm", "nm"]
    assert rows["to_header"].tolist() == [True, True]
    assert rows["soxspipe_recipe"].tolist() == [RECIPE, RECIPE]
    assert rows["qc_comment"].tolist() == ["Order join wavelength (nm)"] * 2


def test_no_join_rows_are_added_when_no_order_joins_were_supplied(log: object) -> None:
    # ARRANGE, ACT
    rows = _join_rows(log, None)

    # ASSERT
    assert rows.empty


def test_no_join_rows_are_added_for_an_empty_dictionary_of_joins(log: object) -> None:
    # ARRANGE, ACT
    rows = _join_rows(log, {})

    # ASSERT
    assert rows.empty


def test_the_join_rows_make_valid_hierarch_cards_that_read_back_in_wavelength_order(log: object) -> None:
    # ARRANGE
    rows = _join_rows(log, {"4-1": 650.0123, "1-3": 550.0, "3-2": 450.5})
    header = fits.Header()

    # ACT
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        add_qc_to_header(header, rows)
        reread = fits.Header.fromstring(header.tostring())

    # ASSERT
    assert str(reread.cards[f"{JOIN_PREFIX} 4-1"]) == (
        f"HIERARCH {JOIN_PREFIX} 4-1 = 650.012 / Order join wavelength (nm)".ljust(80)
    )
    assert reread[f"{JOIN_PREFIX} 4-1"] == pytest.approx(650.012)
    assert toolkit.order_joins_from_header(reread) == pytest.approx((450.5, 550.0, 650.012))


def test_a_header_with_no_join_cards_has_no_joins() -> None:
    # ARRANGE
    header = fits.Header({"OBJECT": "HD 12345"})
    header["HIERARCH ESO QC SNR MEDIAN O1"] = 12.0

    # ACT, ASSERT
    assert toolkit.order_joins_from_header(header) == ()


@pytest.mark.parametrize("value", [float("nan"), float("inf"), "n/a", None])
def test_a_join_card_whose_value_is_not_a_finite_number_is_skipped(value: object) -> None:
    # ARRANGE: A DICTIONARY, BECAUSE A FITS HEADER REFUSES A NON-FINITE FLOAT
    header = {f"{JOIN_PREFIX} 2-1": value, f"{JOIN_PREFIX} 1-3": 550.0}

    # ACT, ASSERT
    assert toolkit.order_joins_from_header(header) == (550.0,)


def test_cards_that_only_start_like_a_join_card_are_not_read_as_joins() -> None:
    # ARRANGE
    header = {
        f"{JOIN_PREFIX} 1": 500.0,
        f"{JOIN_PREFIX} 1-2-3": 600.0,
        f"{JOIN_PREFIX} 1-2 PX": 700.0,
        "ESO QC ORDER JOIN RATIO 4-1": 1.1,
        "ESO QC ORDER JOIN RATIO 4-1 ERR": 0.02,
        "HIERARCH ESO QC ORDER JOIN RATIO 4-1": 1.1,
    }

    # ACT, ASSERT
    assert toolkit.order_joins_from_header(header) == ()


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
def test_a_join_with_a_wavelength_that_is_not_finite_gets_no_row_and_no_card(log: object, bad: float) -> None:
    # ARRANGE, ACT
    rows = _join_rows(log, {"4-1": bad, "1-3": 550.0})
    header = fits.Header()
    add_qc_to_header(header, rows)

    # ASSERT
    assert rows["qc_name"].tolist() == ["ORDER JOIN WAVE 1-3"]
    assert [card.keyword for card in header.cards] == [f"{JOIN_PREFIX} 1-3"]


def test_the_longest_nir_join_card_fits_the_card_with_its_comment_uncut(log: object) -> None:
    # ARRANGE
    rows = _join_rows(log, {"23-24": 1852.8621}, arm="NIR")
    header = fits.Header()

    # ACT
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        add_qc_to_header(header, rows)
        text = str(header.cards[0])

    # ASSERT
    assert text == f"HIERARCH {JOIN_PREFIX} 23-24 = 1852.862 / Order join wavelength (nm)".ljust(80)


def test_mark_order_joins_draws_one_dashed_line_for_each_wavelength_on_each_panel() -> None:
    # ARRANGE
    figure = Figure()
    panels = [figure.add_subplot(2, 1, 1), figure.add_subplot(2, 1, 2)]
    for panel in panels:
        panel.set_xlim(400.0, 900.0)
        panel.set_ylim(0.0, 10.0)

    # ACT
    toolkit.mark_order_joins([550.0, 650.0], panels)

    # ASSERT
    for panel in panels:
        assert [float(line.get_xdata()[0]) for line in panel.lines] == [550.0, 650.0]
        assert all(line.get_linestyle() == "--" for line in panel.lines)
        assert [text.get_text() for text in panel.texts] == ["ORDER JOIN", "ORDER JOIN"]
    assert np.isclose(panels[0].get_xlim(), (400.0, 900.0)).all()


def test_joins_given_out_of_order_with_a_wavelength_that_is_not_finite_make_rows_from_blue_to_red(log: object) -> None:
    # ARRANGE
    joins = {"4-1": 650.0, "3-2": float("nan"), "1-3": 550.0, "2-4": 450.0}

    # ACT
    rows = _join_rows(log, joins)
    header = fits.Header()
    add_qc_to_header(header, rows)

    # ASSERT
    assert rows["qc_value"].tolist() == [450.0, 550.0, 650.0]
    assert rows["qc_name"].tolist() == ["ORDER JOIN WAVE 2-4", "ORDER JOIN WAVE 1-3", "ORDER JOIN WAVE 4-1"]
    assert [card.keyword for card in header.cards] == [f"{JOIN_PREFIX} {key}" for key in ("2-4", "1-3", "4-1")]


@pytest.mark.parametrize("bad", ["n/a", None], ids=["text", "none"])
def test_a_join_whose_wavelength_is_not_a_number_gets_no_row(bad: object) -> None:
    # ARRANGE, ACT: THE ROWS ARE BUILT DIRECTLY, BECAUSE THE ORDER ASSIGNMENT OF THE CALLER NEEDS A NUMBER
    rows = toolkit._order_join_qc_rows({"4-1": bad, "1-3": 550.0}, RECIPE, OBS_DATE, OBS_DATE)

    # ASSERT
    assert rows["qc_name"].tolist() == ["ORDER JOIN WAVE 1-3"]
