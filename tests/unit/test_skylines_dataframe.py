"""`get_skylines_dataframe` gives the sky-line table an `ISOLATED` column, whatever case the file names it (DY-2693)."""

from __future__ import annotations

import pytest
from astropy.table import Table

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.toolkit import get_skylines_dataframe

pytestmark = pytest.mark.unit


def _serve_table(monkeypatch: pytest.MonkeyPatch, table: Table) -> None:
    """Make the sky-line lookup read ``table`` instead of the shipped FITS file."""
    monkeypatch.setattr(toolkit, "get_calibrations_path", lambda log, settings: "/no/such/folder")
    monkeypatch.setattr(Table, "read", staticmethod(lambda *args, **kwargs: table))


def _table(**flagColumns: list[int]) -> Table:
    """Return a three-line table with the named flag columns."""
    return Table({"WAVELENGTH": [1000.0, 1100.0, 1200.0], "FLUX": [500.0, 600.0, 700.0], **flagColumns})


def test_a_lower_case_isolated_column_is_renamed_to_isolated_upper_case(log, monkeypatch) -> None:
    # ARRANGE
    _serve_table(monkeypatch, _table(isolated=[1, 0, 1]))

    # ACT
    skylinesDF = get_skylines_dataframe(log, {"instrument": "xsh"}, "NIR")

    # ASSERT
    assert list(skylinesDF.columns) == ["WAVELENGTH", "FLUX", "ISOLATED"]
    assert skylinesDF["ISOLATED"].tolist() == [True, False, True]


def test_an_upper_case_isolated_column_is_kept_as_it_is(log, monkeypatch) -> None:
    # ARRANGE
    _serve_table(monkeypatch, _table(ISOLATED=[0, 1, 1]))

    # ACT
    skylinesDF = get_skylines_dataframe(log, {"instrument": "soxs"}, "NIR")

    # ASSERT
    assert list(skylinesDF.columns) == ["WAVELENGTH", "FLUX", "ISOLATED"]
    assert skylinesDF["ISOLATED"].tolist() == [False, True, True]


def test_a_table_with_both_isolated_columns_is_refused_and_named(log, monkeypatch) -> None:
    # ARRANGE
    _serve_table(monkeypatch, _table(isolated=[1, 0, 1], ISOLATED=[0, 1, 1]))

    # ACT AND ASSERT
    with pytest.raises(ValueError, match=r"/no/such/folder/skylines\.fits.*isolated.*ISOLATED"):
        get_skylines_dataframe(log, {"instrument": "xsh"}, "NIR")
