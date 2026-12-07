"""X-Shooter declares every keyword alias that the code reads, as a card or as an absence (DY-2667).

An alias with the value `null` in `xsh_keywords.yaml` is absent for X-Shooter: it has no such card. An alias that the
file does not list at all is a mistake, and every X-Shooter recipe then fails before it reads a frame.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pytest
import yaml

from soxspipe.commonutils.data_organiser import _harvest_keyword_columns
from soxspipe.commonutils.keyword_lookup import AbsentKeywordError, keyword_lookup
from soxspipe.commonutils.set_of_files import set_of_files
from tests.factories import pipeline_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(__file__).resolve().parents[2] / "soxspipe"
RESOURCES_DIR = PACKAGE_DIR / "resources"
ALIAS_PATTERN = re.compile(r"""\bkw\(\s*["']([A-Z][A-Z0-9_]*)["']""")


def _load_aliases(instrument: str) -> dict[str, Any]:
    with open(RESOURCES_DIR / f"{instrument}_keywords.yaml") as handle:
        return yaml.safe_load(handle)


def _summary_key_aliases() -> set[str]:
    with open(PACKAGE_DIR / "advanced_settings.yaml") as handle:
        summaryKeys = yaml.safe_load(handle)["summary-keys"]
    return {alias for aliases in summaryKeys.values() for alias in aliases}


def _aliases_read_in_source() -> set[str]:
    aliases: set[str] = set()
    for path in PACKAGE_DIR.rglob("*.py"):
        aliases.update(ALIAS_PATTERN.findall(path.read_text()))
    return aliases


def test_xsh_declares_every_alias_that_soxs_declares() -> None:
    # ARRANGE
    soxsAliases = set(_load_aliases("soxs"))

    # ACT
    missing = sorted(soxsAliases - set(_load_aliases("xsh")))

    # ASSERT
    assert missing == []


def test_xsh_declares_every_alias_in_the_summary_keys() -> None:
    # ARRANGE
    summaryAliases = _summary_key_aliases()

    # ACT
    missing = sorted(summaryAliases - set(_load_aliases("xsh")))

    # ASSERT
    assert missing == []


def test_xsh_declares_every_alias_the_source_reads_by_name() -> None:
    # ARRANGE
    readAliases = _aliases_read_in_source()

    # ACT
    missing = sorted(readAliases - set(_load_aliases("xsh")))

    # ASSERT
    assert missing == []


def test_looking_up_an_alias_that_xsh_lacks_raises_the_absent_keyword_error(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get

    # ACT
    with pytest.raises(AbsentKeywordError) as raised:
        kw("CP_TEMP_C")

    # ASSERT
    assert "CP_TEMP_C" in str(raised.value)
    assert "xsh" in str(raised.value)


def test_the_absent_keyword_error_is_a_lookup_error(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get

    # ACT
    with pytest.raises(LookupError) as raised:
        kw("CP_TEMP_C")

    # ASSERT
    assert isinstance(raised.value, AbsentKeywordError)


def test_looking_up_an_alias_that_no_instrument_declares_is_not_an_absent_keyword_error(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get

    # ACT
    with pytest.raises(LookupError) as raised:
        kw("NO_SUCH_ALIAS")

    # ASSERT
    assert not isinstance(raised.value, AbsentKeywordError)


def test_soxs_resolves_the_aliases_that_xsh_lacks(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get

    # ACT
    cards = kw(["DET_NDSAMPLES", "SEQ_EXPTIME", "NIR_TEMP_K", "OFFSET_RA"])

    # ASSERT
    assert cards == [
        "ESO DET NDSAMPLES",
        "ESO DET SEQ1 EXPTIME",
        "ESO INS TEMP217 VAL",
        "HIERARCH ESO SEQ FIXOFF RA",
    ]


def _summary_settings(tmp_path: Path, instrument: str, aliases: list[str]) -> dict[str, Any]:
    return pipeline_settings(
        tmp_path,
        instrument=instrument,
        overrides={"summary-keys": {"default": aliases, "verbose": aliases, "nodding_extras": []}},
    )


def test_the_xsh_summary_leaves_out_an_alias_that_xsh_lacks(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    settings = _summary_settings(tmp_path, "xsh", ["DPR_TYPE", "SEQ_EXPTIME", "DET_NDSAMPLES"])

    # ACT
    sof = set_of_files(log=log, settings=settings)

    # ASSERT
    assert sof.keys == ["ESO DPR TYPE", "ESO DET NDSAMPLES", "file"]


def test_the_soxs_summary_keeps_every_alias(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    settings = _summary_settings(tmp_path, "soxs", ["DPR_TYPE", "SEQ_EXPTIME", "DET_NDSAMPLES"])

    # ACT
    sof = set_of_files(log=log, settings=settings)

    # ASSERT
    assert sof.keys == ["ESO DPR TYPE", "ESO DET SEQ1 EXPTIME", "ESO DET NDSAMPLES", "file"]


def test_the_summary_still_fails_on_an_alias_that_no_instrument_declares(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    settings = _summary_settings(tmp_path, "xsh", ["DPR_TYPE", "NO_SUCH_ALIAS"])

    # ACT
    with pytest.raises(LookupError, match="NO_SUCH_ALIAS"):
        set_of_files(log=log, settings=settings)


def test_the_header_harvest_skips_an_absent_alias_without_a_warning(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get

    # ACT
    columns = _harvest_keyword_columns(kw, ["EXPTIME", "SWSIM_VIS", "SWSIM_UVB", "AFC1_POS1", "DET_NDSAMPLES"], log)

    # ASSERT
    assert columns == ["exptime", "eso det ndsamples"]
    assert [level for level, _ in log.messages if level == "warning"] == []


def test_the_header_harvest_warns_about_an_alias_that_no_instrument_declares(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get

    # ACT
    columns = _harvest_keyword_columns(kw, ["EXPTIME", "NO_SUCH_ALIAS"], log)

    # ASSERT
    assert columns == ["exptime"]
    assert ("warning", "Keyword 'NO_SUCH_ALIAS' not found in lookup table.") in log.messages
