"""Unit contracts for the late-frame rejoin and session regroup helpers (DY-263, DY-274)."""

from __future__ import annotations

import os
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from soxspipe.commonutils.data_organiser import _validate_owned_path
from soxspipe.commonutils.group_minimum_frames import SetupAndNightFrames
from soxspipe.commonutils.join_sofs import JOIN_RECIPE
from soxspipe.commonutils.late_frame_rejoin import (
    PLACEHOLDER_PRODUCT_FILE,
    collect_sof_name_pins,
    delete_stale_files,
    find_consumer_sofs,
    find_rejoined_sofs,
    format_rejoin_summary,
    format_requeue_summary,
    partition_labels,
    pin_rejoined_sof_names,
    read_set_members,
    reset_rejoined_sofs,
    session_map_tables,
    stale_product_paths,
)
from soxspipe.commonutils.phase3_product_writer import reject_failed_product

pytestmark = pytest.mark.unit

OLD_SOF = "20240102T060411_MFLAT.sof"
NEW_SOF = "20240102T060416_MFLAT.sof"
MEMBERS = frozenset({"a.fits", "b.fits"})


def _groups(recipe="mflat", filepaths=("a.fits", "b.fits", "c.fits")):
    return pd.DataFrame([{"sof": NEW_SOF, "recipe": recipe, "filepaths": list(filepaths)}])


def test_pin_gives_the_old_name_to_a_group_that_holds_every_old_member() -> None:
    # ARRANGE
    groups = _groups()

    # ACT
    pinned = pin_rejoined_sof_names(groups, {OLD_SOF: ("mflat", MEMBERS)})

    # ASSERT
    assert pinned["sof"].tolist() == [OLD_SOF]


def test_pin_does_not_change_the_frame_it_is_given() -> None:
    # ARRANGE
    groups = _groups()

    # ACT
    pin_rejoined_sof_names(groups, {OLD_SOF: ("mflat", MEMBERS)})

    # ASSERT
    assert groups["sof"].tolist() == [NEW_SOF]


def test_pin_keeps_the_new_name_when_the_group_lacks_an_old_member() -> None:
    # ARRANGE
    groups = _groups(filepaths=("a.fits", "c.fits"))

    # ACT
    pinned = pin_rejoined_sof_names(groups, {OLD_SOF: ("mflat", MEMBERS)})

    # ASSERT
    assert pinned["sof"].tolist() == [NEW_SOF]


def test_pin_keeps_the_new_name_when_the_recipe_differs() -> None:
    # ARRANGE
    groups = _groups(recipe="order_centres")

    # ACT
    pinned = pin_rejoined_sof_names(groups, {OLD_SOF: ("mflat", MEMBERS)})

    # ASSERT
    assert pinned["sof"].tolist() == [NEW_SOF]


def test_pin_passes_an_empty_frame_through() -> None:
    # ARRANGE
    groups = pd.DataFrame()

    # ACT
    pinned = pin_rejoined_sof_names(groups, {OLD_SOF: ("mflat", MEMBERS)})

    # ASSERT
    assert pinned.empty


def test_summary_names_every_regrouped_sof_in_order() -> None:
    # ARRANGE
    sofs = [NEW_SOF, OLD_SOF]

    # ACT
    summary = format_rejoin_summary(sofs)

    # ASSERT
    assert summary.startswith("2 SOF(S)")
    assert summary.index(OLD_SOF) < summary.index(NEW_SOF)


def _database_with_a_late_frame(arm, tech, dprType="LAMP,FLAT"):
    """A database holding one processed member and one late frame of the same set, both with the given arm and tech."""
    connection = sqlite3.connect(":memory:")
    connection.execute(
        "CREATE TABLE raw_frames_valid (filepath TEXT, processed INTEGER, `eso tpl start` TEXT, "
        "`eso seq arm` TEXT, `eso dpr tech` TEXT, `eso dpr type` TEXT)"
    )
    connection.execute("CREATE TABLE sof_map_test (file TEXT, tag TEXT, sof TEXT, filepath TEXT, complete INT)")
    connection.execute("CREATE TABLE product_frames (sof TEXT, recipe TEXT)")
    connection.executemany(
        "INSERT INTO raw_frames_valid VALUES (?, ?, '2024-01-02T06:04:00', ?, ?, ?)",
        [("a.fits", 1, arm, tech, dprType), ("b.fits", 0, arm, tech, dprType)],
    )
    connection.execute("INSERT INTO sof_map_test VALUES ('a.fits', 'T', ?, 'a.fits', 1)", (OLD_SOF,))
    connection.execute("INSERT INTO product_frames VALUES (?, 'mflat')", (OLD_SOF,))
    return connection


@pytest.mark.parametrize("arm, tech", [(None, "IMAGE"), ("VIS", None), ("VIS", "IMAGE"), ("NIR", None)])
def test_a_null_arm_or_tech_does_not_hide_a_late_frame_from_its_set(arm, tech) -> None:
    # ARRANGE
    connection = _database_with_a_late_frame(arm, tech)

    # ACT
    rejoined = find_rejoined_sofs(connection, "sof_map_test", ["eso seq arm", "eso dpr tech", "eso dpr type"])

    # ASSERT
    connection.close()
    assert rejoined == {OLD_SOF: ("mflat", frozenset({"a.fits"}))}


def test_a_frame_with_no_template_start_does_not_rejoin_when_no_frame_groups_by_setup_and_night() -> None:
    # ARRANGE
    connection = _database_with_a_late_frame("VIS", "IMAGE")
    keys = ["eso seq arm", "eso dpr tech", "eso dpr type"]
    withStart = find_rejoined_sofs(connection, "sof_map_test", keys)
    connection.execute("UPDATE raw_frames_valid SET `eso tpl start` = NULL WHERE filepath = 'b.fits'")

    # ACT
    byDefault = find_rejoined_sofs(connection, "sof_map_test", keys)
    byEmptySet = find_rejoined_sofs(connection, "sof_map_test", keys, SetupAndNightFrames())

    # ASSERT
    connection.close()
    assert withStart == {OLD_SOF: ("mflat", frozenset({"a.fits"}))}
    assert byDefault == byEmptySet == {}
    assert SetupAndNightFrames().sql_condition("r") == ("0", [])


def test_delete_stale_files_removes_files_and_warns_about_one_it_cannot_remove(tmp_path, log) -> None:
    # ARRANGE
    removable = tmp_path / "product.fits"
    removable.write_text("stale")
    unremovable = tmp_path / "a_directory"
    unremovable.mkdir()
    missing = tmp_path / "gone.fits"

    # ACT
    delete_stale_files([removable, unremovable, missing], log)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert not removable.exists()
    assert len(warnings) == 1 and "a_directory" in warnings[0]


def test_a_nir_image_frame_with_a_null_type_is_hidden_like_any_other_off_frame() -> None:
    # ARRANGE
    connection = _database_with_a_late_frame("NIR", "IMAGE", dprType=None)

    # ACT
    rejoined = find_rejoined_sofs(connection, "sof_map_test", ["eso seq arm", "eso dpr tech", "eso dpr type"])

    # ASSERT
    connection.close()
    assert rejoined == {}


# SESSION REGROUP HELPERS (DY-274)


def _workspace_with_two_sessions():
    """A database where `alpha` holds a set of two raw frames and a calibration row, and `beta` holds one raw frame."""
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE raw_frames (filepath TEXT)")
    connection.executemany("INSERT INTO raw_frames VALUES (?)", [("a.fits",), ("b.fits",), ("c.fits",)])
    connection.execute("CREATE TABLE product_frames (sof TEXT, recipe TEXT)")
    connection.executemany("INSERT INTO product_frames VALUES (?, ?)", [(OLD_SOF, "mflat"), ("NO_RAW.sof", "mflat")])
    for table in ("sof_map_alpha", "sof_map_beta", "z_sof_map", "sof_map_not_a_session_name_that_is_far_too_long"):
        connection.execute(f"CREATE TABLE {table} (file TEXT, tag TEXT, sof TEXT, filepath TEXT, complete INT)")  # noqa: S608
    connection.executemany(
        "INSERT INTO sof_map_alpha (sof, filepath) VALUES (?, ?)",
        [(OLD_SOF, "a.fits"), (OLD_SOF, "b.fits"), (OLD_SOF, "./reduced/master_bias.fits"), ("NO_RAW.sof", "x.fits")],
    )
    connection.execute("INSERT INTO sof_map_beta (sof, filepath) VALUES (?, ?)", (OLD_SOF, "c.fits"))
    return connection


def test_session_map_tables_lists_only_the_tables_that_sessions_own() -> None:
    # ARRANGE
    connection = _workspace_with_two_sessions()

    # ACT
    tables = session_map_tables(connection)

    # ASSERT
    connection.close()
    assert tables == ["sof_map_alpha", "sof_map_beta"]


def test_read_set_members_leaves_out_calibration_rows_and_sets_without_a_recipe() -> None:
    # ARRANGE
    connection = _workspace_with_two_sessions()

    # ACT
    members = read_set_members(connection, "sof_map_alpha")

    # ASSERT
    connection.close()
    assert members == {OLD_SOF: ("mflat", frozenset({"a.fits", "b.fits"}))}


def test_collect_name_pins_joins_the_frames_a_set_has_in_each_session() -> None:
    # ARRANGE
    connection = _workspace_with_two_sessions()

    # ACT
    pins = collect_sof_name_pins(connection, "sof_map_beta", {})

    # ASSERT
    connection.close()
    assert pins == {OLD_SOF: ("mflat", frozenset({"a.fits", "b.fits", "c.fits"}))}


def test_collect_name_pins_keeps_the_pinned_names_first() -> None:
    # ARRANGE
    connection = _workspace_with_two_sessions()
    pinned = {NEW_SOF: ("mflat", frozenset({"z.fits"}))}

    # ACT
    pins = collect_sof_name_pins(connection, "sof_map_alpha", pinned)

    # ASSERT
    connection.close()
    assert list(pins) == [NEW_SOF, OLD_SOF]


def test_partition_labels_name_the_known_set_of_each_frame_of_one_recipe() -> None:
    # ARRANGE
    pins = {
        OLD_SOF: ("mflat", frozenset({"a.fits", "b.fits"})),
        NEW_SOF: ("order_centres", frozenset({"c.fits"})),
    }

    # ACT
    labels = partition_labels(pins, "mflat")

    # ASSERT
    assert labels == {"a.fits": OLD_SOF, "b.fits": OLD_SOF}


def test_partition_labels_leave_out_the_excluded_sets() -> None:
    # ARRANGE
    pins = {OLD_SOF: ("mflat", MEMBERS), NEW_SOF: ("mflat", frozenset({"c.fits"}))}

    # ACT
    labels = partition_labels(pins, "mflat", excludedSofs=[OLD_SOF])

    # ASSERT
    assert labels == {"c.fits": NEW_SOF}


def test_find_rejoined_sofs_does_not_read_the_frames_when_the_sof_map_is_empty() -> None:
    # ARRANGE: THERE IS NO `raw_frames_valid` TABLE, SO READING THE FRAMES WOULD RAISE
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE sof_map_test (file TEXT, tag TEXT, sof TEXT, filepath TEXT, complete INT)")

    # ACT
    rejoined = find_rejoined_sofs(connection, "sof_map_test", ["eso seq arm"])

    # ASSERT
    connection.close()
    assert rejoined == {}


# CONSUMERS OF A REJOINED SET (DY-264)

ROOT_SOF = "ROOT.sof"
LEVEL_ONE_SOF = "LEVEL_ONE.sof"
LEVEL_TWO_SOF = "LEVEL_TWO.sof"
LEVEL_THREE_SOF = "LEVEL_THREE.sof"
UNRELATED_SOF = "UNRELATED.sof"


def _chain_of_consumers():
    """A session map where each SOF takes the product of the one before it, and the last takes none of them."""
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE raw_frames (filepath TEXT)")
    connection.execute("CREATE TABLE product_frames (sof TEXT, recipe TEXT, file TEXT, filepath TEXT)")
    connection.execute("CREATE TABLE sof_map_test (file TEXT, tag TEXT, sof TEXT, filepath TEXT, complete INT)")
    chain = [ROOT_SOF, LEVEL_ONE_SOF, LEVEL_TWO_SOF, LEVEL_THREE_SOF, UNRELATED_SOF]
    for sof in chain:
        connection.execute("INSERT INTO raw_frames VALUES (?)", (f"{sof}.raw",))
        connection.execute("INSERT INTO sof_map_test (sof, filepath) VALUES (?, ?)", (sof, f"{sof}.raw"))
        connection.execute(
            "INSERT INTO product_frames VALUES (?, 'recipe', 'product.fits', ?)", (sof, f"{sof}.product")
        )
    # A PRODUCT TAKEN AS AN INPUT IS LISTED IN THE CONSUMER'S SOF MAP BESIDE ITS RAW FRAMES
    for upstream, consumer in zip(chain[:3], chain[1:4], strict=True):
        connection.execute("INSERT INTO sof_map_test (sof, filepath) VALUES (?, ?)", (consumer, f"{upstream}.product"))
    return connection


def test_find_consumer_sofs_follows_the_products_through_every_level(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert list(consumers) == sorted([LEVEL_ONE_SOF, LEVEL_TWO_SOF, LEVEL_THREE_SOF])


def test_find_consumer_sofs_returns_the_recipe_and_raw_frames_of_each_consumer(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert consumers[LEVEL_TWO_SOF] == ("recipe", frozenset({f"{LEVEL_TWO_SOF}.raw"}))


def test_find_consumer_sofs_leaves_out_the_sofs_it_starts_from(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF, LEVEL_ONE_SOF], log)

    # ASSERT
    connection.close()
    assert list(consumers) == sorted([LEVEL_TWO_SOF, LEVEL_THREE_SOF])


def test_find_consumer_sofs_stops_when_two_sofs_take_each_others_products(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()
    connection.execute(
        "INSERT INTO sof_map_test (sof, filepath) VALUES (?, ?)", (LEVEL_ONE_SOF, f"{LEVEL_THREE_SOF}.product")
    )

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert list(consumers) == sorted([LEVEL_ONE_SOF, LEVEL_TWO_SOF, LEVEL_THREE_SOF])


def test_find_consumer_sofs_ignores_a_product_with_the_placeholder_file_name(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()
    connection.execute("UPDATE product_frames SET file = ? WHERE sof = ?", (PLACEHOLDER_PRODUCT_FILE, ROOT_SOF))

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert consumers == {}


def test_find_consumer_sofs_finds_nothing_when_no_sof_is_given(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [], log)

    # ASSERT
    connection.close()
    assert consumers == {}


def test_find_consumer_sofs_warns_about_a_consumer_it_cannot_queue_again(log) -> None:
    # ARRANGE: LEVEL TWO HAS NO RAW FRAME IN THE `raw_frames` TABLE, SO IT CANNOT BE GROUPED AGAIN
    connection = _chain_of_consumers()
    connection.execute("DELETE FROM raw_frames WHERE filepath = ?", (f"{LEVEL_TWO_SOF}.raw",))

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    warnings = [message for level, message in log.messages if level == "warning"]
    assert LEVEL_TWO_SOF not in consumers
    assert len(warnings) == 1 and LEVEL_TWO_SOF in warnings[0]


def test_find_consumer_sofs_returns_a_join_sof_that_lists_only_products_without_a_warning(log) -> None:
    # ARRANGE: A JOIN SOF LISTS THE PRODUCT OF LEVEL ONE AND NO RAW FRAME (DY-2599)
    connection = _chain_of_consumers()
    joinSof = "JOIN.sof"
    connection.execute("INSERT INTO sof_map_test (sof, filepath) VALUES (?, ?)", (joinSof, f"{LEVEL_ONE_SOF}.product"))
    connection.execute("INSERT INTO product_frames VALUES (?, ?, 'ph3.fits', 'JOIN.product')", (joinSof, JOIN_RECIPE))

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert consumers[joinSof] == (JOIN_RECIPE, frozenset())
    assert [message for level, message in log.messages if level == "warning"] == []


def test_find_consumer_sofs_still_warns_about_a_memberless_consumer_that_is_not_a_join(log) -> None:
    # ARRANGE: A SOF OF ANOTHER RECIPE THAT LISTS ONLY A PRODUCT CANNOT BE GROUPED AGAIN
    connection = _chain_of_consumers()
    orphanSof = "ORPHAN.sof"
    connection.execute(
        "INSERT INTO sof_map_test (sof, filepath) VALUES (?, ?)", (orphanSof, f"{LEVEL_ONE_SOF}.product")
    )
    connection.execute("INSERT INTO product_frames VALUES (?, 'stare_obj', 'o.fits', 'ORPHAN.product')", (orphanSof,))

    # ACT
    consumers = find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    warnings = [message for level, message in log.messages if level == "warning"]
    assert orphanSof not in consumers
    assert len(warnings) == 1 and orphanSof in warnings[0]


def test_find_consumer_sofs_does_not_warn_when_every_consumer_can_be_queued_again(log) -> None:
    # ARRANGE
    connection = _chain_of_consumers()

    # ACT
    find_consumer_sofs(connection, "sof_map_test", [ROOT_SOF], log)

    # ASSERT
    connection.close()
    assert [message for level, message in log.messages if level == "warning"] == []


def test_requeue_summary_names_every_consumer_in_order() -> None:
    # ARRANGE
    sofs = [NEW_SOF, OLD_SOF]

    # ACT
    summary = format_requeue_summary(sofs)

    # ASSERT
    assert summary.startswith("2 SOF(S) USE A PRODUCT THAT WILL BE REBUILT")
    assert summary.endswith(f": {OLD_SOF}, {NEW_SOF}")


PH3_STEM = "SOXS_20260102T030405_STARE_ph3"
JOIN_SOF = "20260102T030405_VISNIR_JOIN_STARE_OBJECT.sof"
STALE_PH3_NAMES = (
    f"{PH3_STEM}.fits",
    f"{PH3_STEM}_preview.png",
    f"{PH3_STEM}_2D.fits",
    f"{PH3_STEM}_2D_NOSKYSUB.fits",
    f"{PH3_STEM}_FAILED.fits",
)


def _workspace_with_a_product_row(
    tmp_path: Path, filepath: str, sof: str = JOIN_SOF
) -> tuple[Path, sqlite3.Connection]:
    """Return the workspace root and a connection whose `product_frames` holds one row for `filepath`."""
    reducedDir = tmp_path / "reduced"
    (reducedDir / "product").mkdir(parents=True)
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE product_frames (sof TEXT, filepath TEXT, file TEXT)")
    connection.execute("INSERT INTO product_frames VALUES (?, ?, ?)", (sof, filepath, Path(filepath).name))
    return tmp_path, connection


def _stale_names(connection: sqlite3.Connection, workspaceRoot: Path, log, sof: str = JOIN_SOF) -> set[str]:
    stalePaths = stale_product_paths(connection, [sof], workspaceRoot, _validate_owned_path, log)
    return {path.name for path in stalePaths}


def test_a_stale_phase3_product_returns_its_ancillary_and_failed_files(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    for name in STALE_PH3_NAMES:
        (root / "reduced" / "product" / name).write_text("stale")

    # ACT
    names = _stale_names(connection, root, log)

    # ASSERT
    assert set(STALE_PH3_NAMES) <= names
    assert f"{PH3_STEM}_ERROR.log" in names


def test_a_stale_phase3_product_returns_the_ancillary_files_of_its_failed_stem(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    failedPreview = root / "reduced" / "product" / f"{PH3_STEM}_FAILED_preview.png"
    failedPreview.write_text("stale")

    # ACT
    names = _stale_names(connection, root, log)

    # ASSERT
    assert failedPreview.name in names


def test_a_file_with_an_unrelated_name_beside_a_phase3_product_is_not_returned(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    (root / "reduced" / "product" / f"{PH3_STEM}_notes.txt").write_text("keep")
    (root / "reduced" / "product" / f"{PH3_STEM}_preview.png").write_text("stale")

    # ACT
    names = _stale_names(connection, root, log)

    # ASSERT
    assert f"{PH3_STEM}_notes.txt" not in names
    assert f"{PH3_STEM}_preview.png" in names


def test_a_symlinked_ancillary_file_is_not_returned_and_is_logged(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    target = tmp_path / "elsewhere.png"
    target.write_text("precious")
    (root / "reduced" / "product" / f"{PH3_STEM}_preview.png").symlink_to(target)

    # ACT
    names = _stale_names(connection, root, log)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert f"{PH3_STEM}_preview.png" not in names
    assert any("symlink" in message and "_preview.png" in message for message in warnings)


def test_a_product_that_is_not_a_phase3_product_returns_only_itself_and_its_error_log(tmp_path, log) -> None:
    # ARRANGE
    stem = "20260102T030405_VIS_STARE_SPECTRUM"
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{stem}.fits", sof="a.sof")
    for name in (f"{stem}.fits", f"{stem}_preview.png", f"{stem}_2D.fits", f"{stem}_FAILED.fits"):
        (root / "reduced" / "product" / name).write_text("data")

    # ACT
    names = _stale_names(connection, root, log, sof="a.sof")

    # ASSERT
    assert names == {f"{stem}.fits", f"{stem}_ERROR.log"}


def test_a_phase3_product_in_a_missing_folder_returns_without_raising(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/gone/{PH3_STEM}.fits")

    # ACT
    names = _stale_names(connection, root, log)

    # ASSERT
    assert {f"{PH3_STEM}.fits", f"{PH3_STEM}_FAILED.fits"} <= names
    assert not [message for level, message in log.messages if level == "warning"]


def test_a_phase3_product_outside_the_reduced_folder_never_has_its_folder_listed(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / f"{PH3_STEM}_preview.png").write_text("not ours")
    root, connection = _workspace_with_a_product_row(tmp_path, str(outside / f"{PH3_STEM}.fits"))
    listed = []
    realListdir = os.listdir
    monkeypatch.setattr(
        "soxspipe.commonutils.late_frame_rejoin.os.listdir", lambda path: listed.append(path) or realListdir(path)
    )

    # ACT
    stalePaths = stale_product_paths(connection, [JOIN_SOF], root, _validate_owned_path, log)

    # ASSERT
    assert stalePaths == []
    assert listed == []
    assert any("not a safe path" in message for level, message in log.messages if level == "warning")


def test_deleting_the_stale_paths_of_a_join_sof_removes_its_phase3_files_and_keeps_other_files(tmp_path, log) -> None:
    # ARRANGE
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    productDir = root / "reduced" / "product"
    for name in STALE_PH3_NAMES:
        (productDir / name).write_text("stale")
    unrelated = productDir / f"{PH3_STEM}_notes.txt"
    unrelated.write_text("keep")

    # ACT
    delete_stale_files(stale_product_paths(connection, [JOIN_SOF], root, _validate_owned_path, log), log)

    # ASSERT
    assert [name for name in STALE_PH3_NAMES if (productDir / name).exists()] == []
    assert unrelated.exists()


JOINED_NAMES = (
    f"{PH3_STEM}.fits",
    f"{PH3_STEM}_preview.png",
    f"{PH3_STEM}_UVVIS_2D.fits",
    f"{PH3_STEM}_NIR_2D.fits",
    f"{PH3_STEM}_UVVIS_2D_NOSKYSUB.fits",
    f"{PH3_STEM}_NIR_2D_NOSKYSUB.fits",
)
FAILED_JOINED_NAMES = {
    f"{PH3_STEM}_FAILED.fits",
    f"{PH3_STEM}_FAILED_UVVIS_2D.fits",
    f"{PH3_STEM}_FAILED_NIR_2D.fits",
    f"{PH3_STEM}_FAILED_UVVIS_2D_NOSKYSUB.fits",
    f"{PH3_STEM}_FAILED_NIR_2D_NOSKYSUB.fits",
}


def test_a_rejoin_removes_the_failed_set_of_a_joined_product_and_the_next_failure_can_be_renamed(tmp_path, log) -> None:
    # ARRANGE: A JOINED PRODUCT THAT FAILED THE CHECKER, RENAMED BY THE RECIPE'S OWN RENAME
    root, connection = _workspace_with_a_product_row(tmp_path, f"reduced/product/{PH3_STEM}.fits")
    folder = root / "reduced" / "product"
    for name in JOINED_NAMES:
        (folder / name).write_text("stale")
    reject_failed_product(folder / f"{PH3_STEM}.fits", [root / "reduced"])
    assert {path.name for path in folder.iterdir()} == FAILED_JOINED_NAMES

    # ACT: THE REJOIN LISTS THE STALE FILES AND DELETES THEM
    stalePaths = stale_product_paths(connection, [JOIN_SOF], root, _validate_owned_path, log)
    delete_stale_files(stalePaths, log)

    # ASSERT: NO FILE OF THE FAILED SET IS LEFT, SO THE REJOINED PRODUCT CAN FAIL AGAIN AND BE RENAMED
    assert {path.name for path in stalePaths} >= FAILED_JOINED_NAMES
    assert list(folder.iterdir()) == []
    for name in JOINED_NAMES:
        (folder / name).write_text("rejoined")
    rejected = reject_failed_product(folder / f"{PH3_STEM}.fits", [root / "reduced"])
    assert rejected.name == f"{PH3_STEM}_FAILED.fits"
    assert {path.name for path in folder.iterdir()} == FAILED_JOINED_NAMES


def _workspace_with_two_set_rows(tmp_path: Path) -> sqlite3.Connection:
    """Return a connection holding two complete SOFs, each with one `raw_frame_sets` row, in one session."""
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE raw_frames (filepath TEXT, processed INT)")
    connection.execute(
        "CREATE TABLE product_frames (sof TEXT, file TEXT, filepath TEXT, complete INT, set_first_file TEXT, "
        "status TEXT, status_test TEXT)"
    )
    connection.execute("CREATE TABLE sof_map_test (sof TEXT, filepath TEXT)")
    connection.execute("CREATE TABLE raw_frame_sets (sof TEXT, complete INT)")
    for sof in (ROOT_SOF, UNRELATED_SOF):
        connection.execute("INSERT INTO raw_frames VALUES (?, 1)", (f"{sof}.raw",))
        connection.execute(
            "INSERT INTO product_frames VALUES (?, 'p.fits', ?, 1, 'first.fits', 'pass', 'pass')",
            (sof, f"reduced/{sof}.fits"),
        )
        connection.execute("INSERT INTO sof_map_test VALUES (?, ?)", (sof, f"{sof}.raw"))
        connection.execute("INSERT INTO raw_frame_sets VALUES (?, 1)", (sof,))
    return connection


def test_reset_with_keep_set_rows_marks_the_set_row_incomplete_and_leaves_the_other_sets_alone(tmp_path, log) -> None:
    # ARRANGE
    connection = _workspace_with_two_set_rows(tmp_path)
    members = {ROOT_SOF: ("stare_std", frozenset({f"{ROOT_SOF}.raw"}))}

    # ACT
    reset_rejoined_sofs(connection, "sof_map_test", members, tmp_path, _validate_owned_path, log, keepSetRows=True)

    # ASSERT
    assert connection.execute("SELECT sof, complete FROM raw_frame_sets ORDER BY sof").fetchall() == [
        (ROOT_SOF, 0),
        (UNRELATED_SOF, 1),
    ]
    assert connection.execute("SELECT sof FROM sof_map_test").fetchall() == [(UNRELATED_SOF,)]
    assert connection.execute(
        "SELECT complete, set_first_file, status, status_test FROM product_frames WHERE sof = ?", (ROOT_SOF,)
    ).fetchall() == [(0, None, None, None)]
    assert connection.execute(
        "SELECT processed FROM raw_frames WHERE filepath = ?", (f"{ROOT_SOF}.raw",)
    ).fetchall() == [(0,)]
    connection.close()


def test_reset_without_keep_set_rows_deletes_the_set_row(tmp_path, log) -> None:
    # ARRANGE
    connection = _workspace_with_two_set_rows(tmp_path)
    members = {ROOT_SOF: ("stare_std", frozenset({f"{ROOT_SOF}.raw"}))}

    # ACT
    reset_rejoined_sofs(connection, "sof_map_test", members, tmp_path, _validate_owned_path, log)

    # ASSERT
    assert connection.execute("SELECT sof FROM raw_frame_sets").fetchall() == [(UNRELATED_SOF,)]
    connection.close()
