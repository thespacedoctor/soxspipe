"""Integration contracts for the edge cases of the X-Shooter UVB master-flat set of both lamps (DY-2704).

The merge of the D2-lamp and QTH-lamp flats is for the UVB arm only, needs both lamps with the minimum frames of each,
names the set after its earliest frame, and regroups the one-lamp sets a workspace already holds.
"""

from __future__ import annotations

import importlib
from pathlib import Path

import pytest

from tests.conftest import RecordingLogger
from tests.factories import insert_frames
from tests.factories.xshooter_frames import lamp_flat_frames
from tests.integration.test_data_organiser_xshooter_completeness import _prepared

pytestmark = pytest.mark.integration

# THE MODULE, NOT THE `data_organiser` CLASS THE PACKAGE EXPORTS UNDER THE SAME NAME
DATA_ORGANISER_MODULE = importlib.import_module("soxspipe.commonutils.data_organiser")

D2_FLAT_TAG = "LAMP,DFLAT_UVB"
QTH_FLAT_TAG = "LAMP,QFLAT_UVB"
# THE MFLAT SETS AND SOF MAP ROWS DEVELOP 39894e43 WROTE FOR VIS AND NIR FRAMES OF BOTH LAMP-FLAT TYPES
VIS_D2_SOF = "20240102T004000_VIS_1X1_FAST_MFLAT_UVB_LOW_D2_0_9X11_7_75S_XSHOOTER.sof"
VIS_QTH_SOF = "20240102T005000_VIS_1X1_FAST_MFLAT_UVB_HIGH_0_9X11_19_32S_XSHOOTER.sof"
OLD_SETS = {
    "VIS": [(VIS_D2_SOF, "LAMP,DFLAT", 5), (VIS_QTH_SOF, "LAMP,QFLAT", 5)],
    "NIR": [
        ("20240102T004000_NIR_MFLAT_UVB_LOW_D2_0_9X11_7_75S_XSHOOTER.sof", "LAMP,DFLAT", 5),
        ("20240102T005000_NIR_MFLAT_UVB_HIGH_0_9X11_19_32S_XSHOOTER.sof", "LAMP,QFLAT", 5),
    ],
}
OLD_VIS_MAP = [
    (VIS_D2_SOF, "LAMP,DFLAT_VIS"),
    (VIS_D2_SOF, "MASTER_BIAS_VIS"),
    (VIS_D2_SOF, "ORDER_TAB_VIS"),
    (VIS_QTH_SOF, "LAMP,QFLAT_VIS"),
    (VIS_QTH_SOF, "MASTER_BIAS_VIS"),
    (VIS_QTH_SOF, "ORDER_TAB_VIS"),
]


def _mflat_sets(organiser) -> list[tuple[str, str, int]]:
    """Return the (SOF, frame type, frame count) of every mflat set."""
    return sorted(
        organiser.conn.execute("SELECT sof, `eso dpr type`, counts FROM raw_frame_sets WHERE recipe = 'mflat'")
    )


def _mflat_map(organiser) -> dict[str, list[str]]:
    """Return the tags of each mflat SOF of the session's SOF map, sorted."""
    rows = organiser.conn.execute("SELECT sof, tag FROM sof_map WHERE sof LIKE '%\\_MFLAT\\_%' ESCAPE '\\'")
    tags: dict[str, list[str]] = {}
    for sof, tag in rows:
        tags.setdefault(sof, []).append(tag)
    return {sof: sorted(values) for sof, values in tags.items()}


def _sof_files(organiser) -> set[str]:
    """Return the names of the mflat SOF files written to the workspace."""
    return {path.name for path in Path(organiser.rootDir).rglob("*_MFLAT_*.sof")}


def _warnings(log: RecordingLogger) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
def test_vis_and_nir_lamp_flats_of_both_types_keep_one_set_for_each_type(tmp_path, monkeypatch, arm) -> None:
    # ACT
    organiser = _prepared(tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", lamp_flat_frames(arm=arm))

    # ASSERT
    assert _mflat_sets(organiser) == OLD_SETS[arm]
    if arm == "VIS":
        mapRows = sorted(set(organiser.conn.execute("SELECT sof, tag FROM sof_map WHERE sof LIKE '%MFLAT%'")))
        assert mapRows == OLD_VIS_MAP
    organiser.conn.close()


@pytest.mark.parametrize(("d2Count", "qthCount"), [(0, 5), (5, 0)], ids=["missing-d2", "missing-qth"])
def test_a_uvb_flat_set_missing_a_lamp_is_not_written_and_is_named_in_a_warning(
    tmp_path, monkeypatch, d2Count, qthCount
) -> None:
    # ARRANGE
    log = RecordingLogger()

    # ACT
    organiser = _prepared(tmp_path, log, monkeypatch, "XSHOOTER", lamp_flat_frames(d2Count=d2Count, qthCount=qthCount))

    # ASSERT
    assert _mflat_sets(organiser) == []
    assert _sof_files(organiser) == set()
    skipped = [message for message in _warnings(log) if "_MFLAT_" in message and "is not written" in message]
    assert skipped, _warnings(log)
    assert "0 LAMP,DFLAT" in skipped[0] if d2Count == 0 else "0 LAMP,QFLAT" in skipped[0]
    organiser.conn.close()


def test_a_uvb_flat_set_with_fewer_than_the_minimum_frames_of_one_lamp_is_not_written(tmp_path, monkeypatch) -> None:
    # ARRANGE
    log = RecordingLogger()

    # ACT
    organiser = _prepared(tmp_path, log, monkeypatch, "XSHOOTER", lamp_flat_frames(d2Count=3, qthCount=1))

    # ASSERT
    assert _mflat_sets(organiser) == []
    assert any("3 LAMP,DFLAT, 1 LAMP,QFLAT" in message for message in _warnings(log)), _warnings(log)
    organiser.conn.close()


def test_a_uvb_flat_set_with_the_minimum_frames_of_each_lamp_is_written(tmp_path, monkeypatch) -> None:
    # ACT
    organiser = _prepared(tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", lamp_flat_frames(d2Count=3, qthCount=3))

    # ASSERT
    (sof,) = _mflat_map(organiser)
    assert _mflat_map(organiser)[sof].count(D2_FLAT_TAG) == 3
    assert _mflat_map(organiser)[sof].count(QTH_FLAT_TAG) == 3
    organiser.conn.close()


@pytest.mark.parametrize(
    ("isQthFirst", "nameMarker"),
    [(False, "_MFLAT_UVB_LOW_D2_UVB_HIGH_1_0X11_7_75S_"), (True, "_MFLAT_UVB_HIGH_UVB_LOW_D2_1_0X11_19_32S_")],
    ids=["d2-first", "qth-first"],
)
def test_the_uvb_flat_set_is_named_after_its_earliest_frame(tmp_path, monkeypatch, isQthFirst, nameMarker) -> None:
    # ACT
    organiser = _prepared(tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", lamp_flat_frames(isQthFirst=isQthFirst))

    # ASSERT
    ((sof, _, count),) = _mflat_sets(organiser)
    assert nameMarker in sof
    assert count == 10
    organiser.conn.close()


def test_qth_flats_of_a_later_session_join_the_d2_flats_of_their_setup_and_night(tmp_path, monkeypatch) -> None:
    # ARRANGE
    organiser = _prepared(tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", lamp_flat_frames(qthCount=0))
    before = _mflat_sets(organiser)
    insert_frames(organiser.conn, lamp_flat_frames(d2Count=0, firstIndex=5, hasCalibrations=False))
    organiser.conn.commit()

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    tags = _mflat_map(organiser)
    assert before == []
    assert len(tags) == 1
    (sofTags,) = tags.values()
    assert sofTags.count(D2_FLAT_TAG) == 5
    assert sofTags.count(QTH_FLAT_TAG) == 5
    organiser.conn.close()


def test_a_workspace_with_one_uvb_flat_set_for_each_lamp_regroups_them_as_one_on_the_next_prep(
    tmp_path, monkeypatch
) -> None:
    # ARRANGE: PREPARE AS BEFORE DY-2704, ONE QUERY AND SO ONE SET FOR EACH LAMP-FLAT TYPE
    with monkeypatch.context() as oldGrouping:
        oldGrouping.setattr(
            DATA_ORGANISER_MODULE, "type_query_sets", lambda instrument, ttypes: [(ttype,) for ttype in ttypes]
        )
        organiser = _prepared(tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", lamp_flat_frames())
    before = _mflat_map(organiser)

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    after = _mflat_map(organiser)
    assert len(before) == 2
    assert len(after) == 1, after
    (sof,) = after
    assert after[sof].count(D2_FLAT_TAG) == 5
    assert after[sof].count(QTH_FLAT_TAG) == 5
    assert _sof_files(organiser) == {sof}
    assert "_MFLAT_UVB_LOW_D2_UVB_HIGH_" in sof
    productSofs = {row[0] for row in organiser.conn.execute("SELECT sof FROM product_frames WHERE recipe = 'mflat'")}
    assert productSofs == {sof}
    assert {row[0] for row in organiser.conn.execute("SELECT sof FROM raw_frame_sets WHERE recipe = 'mflat'")} == {sof}
    organiser.conn.close()


def test_an_old_single_lamp_uvb_flat_sof_is_reset_and_dropped_with_a_warning_on_each_prep(
    tmp_path, monkeypatch
) -> None:
    # ARRANGE: PREPARE AS BEFORE DY-2704, WHICH WROTE A SOF FOR THE D2 FLATS ALONE
    log = RecordingLogger()
    with monkeypatch.context() as oldGrouping:
        oldGrouping.setattr(
            DATA_ORGANISER_MODULE, "type_query_sets", lambda instrument, ttypes: [(ttype,) for ttype in ttypes]
        )
        organiser = _prepared(tmp_path, log, monkeypatch, "XSHOOTER", lamp_flat_frames(qthCount=0))
    before = _mflat_map(organiser)

    # ACT
    for _ in range(2):
        organiser.prepare(report=False)

    # ASSERT
    assert len(before) == 1
    assert _mflat_map(organiser) == {}
    assert _sof_files(organiser) == set()
    assert list(organiser.conn.execute("SELECT sof FROM product_frames WHERE recipe = 'mflat'")) == []
    assert any("is not written" in message and "0 LAMP,QFLAT" in message for message in _warnings(log))
    organiser.conn.close()
