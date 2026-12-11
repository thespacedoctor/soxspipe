"""The data organiser writes one `soxs-join` SOF per observation from `product_frames` (DY-2370).

The workspace database is synthetic: raw frames, science products and the session SOF map are inserted directly, and
`_build_join_sofs` plans and writes the join SOFs from them.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest

import soxspipe.commonutils as commonutils
from soxspipe.commonutils.reducer import reducer
from tests.factories import workspace_organiser

pytestmark = pytest.mark.integration

SESSION = "science"
STATUS_COLUMN = f"status_{SESSION}"
TPL_A = "2024-01-02T03:00:00"
TPL_B = "2024-01-02T05:00:00"
STARE_TECH = "ECHELLE,SLIT,STARE"
NOD_TECH = "ECHELLE,SLIT,NODDING"


@pytest.fixture
def organiser(tmp_path, log, monkeypatch):
    """A SOXS organiser on a synthetic workspace database with one session and no data."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    built = workspace_organiser(tmp_path, log=log)
    built.conn, _ = built._get_or_create_db_connection()
    built.sessionId = SESSION
    built._ensure_session_database_objects(SESSION)
    built.sessionPath = f"{built.sessionsDir}/{SESSION}"
    Path(built.sessionPath, "sof").mkdir(parents=True)
    built._select_instrument(inst="soxs")
    yield built
    built.conn.close()


def _insert(organiser, table: str, rows: list[dict]) -> None:
    """Insert dictionaries into a table, whatever columns they hold."""
    pd.DataFrame(rows).to_sql(table, con=organiser.conn, index=False, if_exists="append")
    organiser.conn.commit()


def _seed_science_sof(
    organiser,
    *,
    arm: str,
    runs: list[tuple[object, object]],
    recipe: str = "stare_obj",
    folder: str = "soxs-stare",
    tech: str = STARE_TECH,
    objectName: str = "SN2024abc",
    first: str = "03:05:00",
    status: str | None = None,
    suffix: str = "",
    dateObs: str | None = None,
) -> str:
    """Add one complete science SOF, its raw frames and its merged spectrum, and return the SOF name."""
    stem = f"20240102T{first.replace(':', '')}_{arm}_{recipe.upper()}_{objectName}{suffix}"
    sof = f"{stem}.sof"
    product = f"{stem}_SPECTRUM.fits"
    frames = [
        {
            "file": f"{stem}-{index}.fits",
            "filepath": f"./raw/2024-01-01/{stem}-{index}.fits",
            "eso obs id": obsId,
            "eso tpl start": tplStart,
            "date-obs": dateObs or f"2024-01-02T{first}.{index:03d}",
            "mjd-obs": 60311.2 + index * 0.0001,
            "mjd-date": "2024-01-01",
            "night start mjd": 60310,
            "eso dpr catg": "SCIENCE",
            "eso dpr type": "OBJECT",
            "eso dpr tech": tech,
            "exptime": 300.0,
            "object": objectName,
            "processed": 1,
        }
        for index, (obsId, tplStart) in enumerate(runs)
    ]
    _insert(organiser, "raw_frames", frames)
    _insert(
        organiser,
        f"sof_map_{SESSION}",
        [
            {"file": f["file"], "filepath": f["filepath"], "tag": f"OBJECT_{arm}", "sof": sof, "complete": 1}
            for f in frames
        ],
    )
    _insert(
        organiser,
        "product_frames",
        [
            {
                "instrume": "SOXS",
                "eso seq arm": arm,
                "file": product,
                "sof": sof,
                "mjd-obs": 60311.2,
                "night start date": "2024-01-01",
                "night start mjd": 60310,
                "eso pro catg": f"SCI_SLIT_FLUX_{arm}",
                "eso pro type": "REDUCED",
                "eso pro tech": tech,
                "slit": "SLIT1.0",
                "recipe": recipe,
                "recipe_order": 12,
                "object": objectName,
                "eso obs id": runs[0][0],
                "complete": 1,
                "filepath": f"./reduced/2024-01-01/{folder}/{product}",
                STATUS_COLUMN: status,
            }
        ],
    )
    return sof


def _seed_2d_product(organiser, sof: str, arm: str, catg: str) -> None:
    """Add a `product_frames` row for a 2D spectrum of a science SOF, as DY-2367 will."""
    _insert(
        organiser,
        "product_frames",
        [
            {
                "instrume": "SOXS",
                "eso seq arm": arm,
                "file": f"{sof}-{catg}.fits",
                "sof": sof,
                "night start date": "2024-01-01",
                "eso pro catg": catg,
                "recipe": "stare_obj",
                "object": "SN2024abc",
                "complete": 1,
                "filepath": f"./reduced/2024-01-01/soxs-stare/{sof}-{catg}.fits",
            }
        ],
    )


def _build(organiser) -> None:
    organiser._build_join_sofs(f"sof_map_{SESSION}")
    organiser._write_sof_files()


def _join_sof_files(organiser) -> dict[str, list[list[str]]]:
    """Return each join SOF file of the session as its lines split into path and tag."""
    return {
        path.name: [line.split() for line in path.read_text().splitlines()]
        for path in sorted(Path(organiser.sessionPath, "sof").glob("*_JOIN_*.sof"))
    }


def test_two_arms_with_the_same_template_run_get_one_join_sof_listing_both_spectra(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], first="03:05:11")
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:00")

    # ACT
    _build(organiser)

    # ASSERT
    files = _join_sof_files(organiser)
    assert list(files) == ["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"]
    assert files["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"] == [
        ["./reduced/2024-01-01/soxs-stare/20240102T030511_VIS_STARE_OBJ_SN2024abc_SPECTRUM.fits", "SCI_SLIT_FLUX_VIS"],
        ["./reduced/2024-01-01/soxs-stare/20240102T030500_NIR_STARE_OBJ_SN2024abc_SPECTRUM.fits", "SCI_SLIT_FLUX_NIR"],
    ]


def _rows(organiser, table: str, where: str = "recipe = 'join'") -> list[dict]:
    cursor = organiser.conn.execute(f"SELECT * FROM {table} WHERE {where} ORDER BY sof")  # noqa: S608
    names = [column[0] for column in cursor.description]
    return [dict(zip(names, row, strict=True)) for row in cursor.fetchall()]


def test_a_lone_uv_vis_spectrum_gets_a_single_arm_join_sof_without_a_warning(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])

    # ACT
    _build(organiser)

    # ASSERT
    files = _join_sof_files(organiser)
    assert list(files) == ["20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"]
    assert [line[1] for line in next(iter(files.values()))] == ["SCI_SLIT_FLUX_VIS"]
    assert not [message for level, message in log.messages if level == "warning"]


def test_arms_that_share_no_template_run_get_one_single_arm_sof_each(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], first="03:05:00")
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_B)], first="05:05:00")

    # ACT
    _build(organiser)

    # ASSERT
    assert sorted(_join_sof_files(organiser)) == [
        "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
        "20240102T050500_NIR_JOIN_STARE_SN2024ABC.sof",
    ]


def test_a_nod_sof_reduced_as_stare_feeds_the_join_with_mode_nod_from_the_file_that_was_written(organiser) -> None:
    # ARRANGE
    organiser.settings = {"soxs-nod": {"reduce-as-stare": True}}
    for arm in ("VIS", "NIR"):
        _seed_science_sof(organiser, arm=arm, runs=[(101, TPL_A)], recipe="nod_obj", folder="soxs-stare", tech=NOD_TECH)

    # ACT
    _build(organiser)

    # ASSERT
    files = _join_sof_files(organiser)
    assert list(files) == ["20240102T030500_VISNIR_JOIN_NOD_SN2024ABC.sof"]
    assert all("/soxs-stare/" in line[0] for line in next(iter(files.values())))
    assert _rows(organiser, "product_frames")[0]["eso pro tech"] == NOD_TECH


@pytest.mark.parametrize(("isStare", "folder"), [(True, "soxs-stare"), (False, "soxs-nod")], ids=["stare", "nod"])
def test_a_regrouped_nod_sof_feeds_the_join_only_the_spectrum_of_the_mode_in_use(organiser, isStare, folder) -> None:
    # ARRANGE: A REGROUP KEEPS THE ROW OF THE OTHER MODE BESIDE THE ROW OF THE MODE IN USE (DY-2709)
    organiser.settings = {"soxs-nod": {"reduce-as-stare": isStare}}
    sof = _seed_science_sof(
        organiser, arm="NIR", runs=[(101, TPL_A)], recipe="nod_obj", folder="soxs-nod", tech=NOD_TECH
    )
    stareRow = _rows(organiser, "product_frames", f"sof = '{sof}'")[0]
    stareFile = stareRow["file"].replace("_SPECTRUM.fits", "_STAREMODE_SPECTRUM.fits")
    _insert(
        organiser,
        "product_frames",
        [{**stareRow, "uuid": None, "file": stareFile, "filepath": f"./reduced/2024-01-01/soxs-stare/{stareFile}"}],
    )

    # ACT
    _build(organiser)

    # ASSERT
    files = _join_sof_files(organiser)
    assert list(files) == ["20240102T030500_NIR_JOIN_NOD_SN2024ABC.sof"]
    assert [Path(line[0]).parent.name for line in next(iter(files.values()))] == [folder]


def test_the_join_sof_is_a_complete_join_recipe_row_that_runs_after_every_other_recipe(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], status="pass")
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11", status="pass")

    # ACT
    _build(organiser)

    # ASSERT
    [product] = _rows(organiser, "product_frames")
    [sets] = _rows(organiser, "raw_frame_sets")
    assert (product["recipe"], product["complete"], product[STATUS_COLUMN], product["eso seq arm"]) == (
        "join",
        1,
        None,
        "VISNIR",
    )
    assert product["recipe_order"] == len(organiser.sofMapLookup) > 12
    assert (sets["recipe"], sets["complete"], sets["sof"]) == ("join", 1, product["sof"])
    assert sets["recipe_order"] == product["recipe_order"]


def test_a_science_sof_with_a_frame_that_has_no_tpl_start_is_reported_and_not_paired(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A), (101, None)])
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")

    # ACT
    _build(organiser)

    # ASSERT
    assert sorted(_join_sof_files(organiser)) == [
        "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
        "20240102T030511_NIR_JOIN_STARE_SN2024ABC.sof",
    ]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "eso tpl start" in warnings[0]
    assert "20240102T030500_VIS_STARE_OBJ_SN2024abc.sof" in warnings[0]


def test_a_frame_with_the_organiser_fill_value_for_its_obs_id_is_reported_and_not_paired(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(-99.99, TPL_A)])
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")

    # ACT
    _build(organiser)

    # ASSERT
    assert len(_join_sof_files(organiser)) == 2
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "eso obs id" in warnings[0]


def test_standard_star_and_calibration_products_are_not_joined(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], recipe="stare_std")

    # ACT
    _build(organiser)

    # ASSERT
    assert _join_sof_files(organiser) == {}


def test_a_second_build_keeps_the_status_of_a_join_sof_and_adds_no_rows(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    organiser.conn.execute(f"UPDATE product_frames SET {STATUS_COLUMN} = 'pass' WHERE recipe = 'join'")  # noqa: S608
    organiser.conn.commit()

    # ACT
    _build(organiser)

    # ASSERT
    [product] = _rows(organiser, "product_frames")
    assert product[STATUS_COLUMN] == "pass"
    assert len(_rows(organiser, "raw_frame_sets")) == 1
    assert len(_rows(organiser, f"sof_map_{SESSION}", "tag LIKE 'SCI_SLIT_FLUX%'")) == 1


def test_a_nir_arm_that_arrives_later_replaces_the_single_arm_sof_with_a_joined_one(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")

    # ACT
    _build(organiser)

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"]
    completeBySof = {row["sof"]: row["complete"] for row in _rows(organiser, "product_frames")}
    assert completeBySof == {
        "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof": 0,
        "20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof": 1,
    }
    assert {row["sof"]: row["complete"] for row in _rows(organiser, "raw_frame_sets")} == completeBySof


def test_x_shooter_workspaces_get_no_join_sofs(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    organiser.instrument = "xsh"

    # ACT
    _build(organiser)

    # ASSERT
    assert _join_sof_files(organiser) == {}


def test_build_sof_files_writes_the_join_sofs_after_the_recipe_sofs(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")

    # ACT
    organiser.build_sof_files()

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"]


def test_a_join_sof_survives_the_failure_of_one_of_its_arms_so_the_recipe_can_fall_back_to_the_other(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], status="fail")
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11", status="pass")

    # ACT
    organiser.build_sof_files()
    organiser.build_sof_files()

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"]
    assert [row["complete"] for row in _rows(organiser, "product_frames")] == [1]
    assert [row["complete"] for row in _rows(organiser, "raw_frame_sets")] == [1]


def _reducer(organiser, log):
    """A reducer on the organiser's workspace database, without a session lookup."""
    collection = reducer.__new__(reducer)
    collection.log = log
    collection.sessionDB = organiser.rootDbPath
    collection.workspaceDirectory = str(Path(organiser.rootDbPath).parent)
    collection.pathToSettings = False
    collection.sessionId = SESSION
    collection.overwrite = False
    return collection


def test_the_reducer_selects_a_join_sof_until_it_passes(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    collection = _reducer(organiser, log)

    # ACT
    before = collection.select_sof_files_to_process(recipe="join", reductionTarget="all")
    organiser.conn.execute(f"UPDATE product_frames SET {STATUS_COLUMN} = 'pass' WHERE recipe = 'join'")  # noqa: S608
    organiser.conn.commit()
    after = collection.select_sof_files_to_process(recipe="join", reductionTarget="all")

    # ASSERT
    assert before.to_dict("records") == [
        {
            "recipe": "join",
            "sof": "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
            "command": "soxspipe join sof/20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
        }
    ]
    assert after.empty


JOIN_SOF_VISNIR = "20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"


@pytest.mark.parametrize(
    ("visStatus", "nirStatus"),
    [("fail", "pass"), ("pass", "fail"), ("fail", "fail"), (None, "pass")],
    ids=["vis-failed", "nir-failed", "both-failed", "vis-never-reduced"],
)
def test_reduce_sof_selects_a_join_sof_whose_arm_failed_or_is_missing_and_no_arm_sof(
    organiser, log, visStatus, nirStatus
) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], status=visStatus)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11", status=nirStatus)
    organiser.build_sof_files()
    organiser.build_sof_files()
    collection = _reducer(organiser, log)

    # ACT
    selected = collection.select_sof_files_to_process(reductionTarget=JOIN_SOF_VISNIR)

    # ASSERT
    assert selected["sof"].tolist() == [JOIN_SOF_VISNIR]
    assert selected["recipe"].tolist() == ["join"]


@pytest.mark.parametrize(
    ("visStatus", "nirStatus"),
    [("fail", "pass"), ("pass", "fail"), ("fail", "fail")],
    ids=["vis-failed", "nir-failed", "both-failed"],
)
def test_reduce_all_selects_a_join_sof_whose_arm_failed_so_the_join_runs_after_the_arms(
    organiser, log, visStatus, nirStatus
) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], status=visStatus)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11", status=nirStatus)
    organiser.build_sof_files()
    organiser.build_sof_files()
    collection = _reducer(organiser, log)

    # ACT
    selected = collection.select_sof_files_to_process(recipe="join", reductionTarget="all")

    # ASSERT
    assert selected["sof"].tolist() == [JOIN_SOF_VISNIR]


def test_a_2d_spectrum_product_row_is_not_taken_for_a_merged_spectrum(organiser) -> None:
    # ARRANGE
    for catg in ("SCI_SLIT_FLUX_2D_VIS", "SCI_SLIT_FLUX_2D_NOSKYSUB_VIS"):
        _insert(
            organiser,
            "product_frames",
            [
                {
                    "instrume": "SOXS",
                    "eso seq arm": "VIS",
                    "file": f"{catg}.fits",
                    "sof": "20240102T030500_VIS_STARE_OBJ_SN2024abc.sof",
                    "eso pro catg": catg,
                    "recipe": "stare_obj",
                    "object": "SN2024abc",
                    "complete": 1,
                    "filepath": f"./reduced/2024-01-01/soxs-stare/{catg}.fits",
                }
            ],
        )
    sof = _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])

    # ACT
    _build(organiser)

    # ASSERT
    assert sof == "20240102T030500_VIS_STARE_OBJ_SN2024abc.sof"
    files = _join_sof_files(organiser)
    assert [line[1] for line in next(iter(files.values()))] == ["SCI_SLIT_FLUX_VIS"]
    assert all("2D" not in line[0] for line in next(iter(files.values())))


def _counts(organiser) -> dict[str, int]:
    """Count the join rows of each table, to compare before and after a failed write."""
    return {
        "product_frames": len(_rows(organiser, "product_frames")),
        "raw_frame_sets": len(_rows(organiser, "raw_frame_sets")),
        "map": len(_rows(organiser, f"sof_map_{SESSION}", "sof LIKE '%_JOIN_%'")),
    }


def test_a_failure_while_writing_leaves_the_database_as_it_was_and_the_next_build_repairs_it(
    organiser, monkeypatch
) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    before = _counts(organiser)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_B)], first="05:05:00")

    def failing_set_row(*_args, **_kwargs):
        raise RuntimeError("the disk is full")

    monkeypatch.setattr("soxspipe.commonutils.join_sofs._join_set_row", failing_set_row)

    # ACT
    with pytest.raises(RuntimeError, match="disk is full"):
        organiser._build_join_sofs(f"sof_map_{SESSION}")
    afterFailure = _counts(organiser)
    monkeypatch.undo()
    _build(organiser)

    # ASSERT
    assert afterFailure == before
    assert not organiser.conn.in_transaction
    assert sorted(_join_sof_files(organiser)) == [
        "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
        "20240102T050500_NIR_JOIN_STARE_SN2024ABC.sof",
    ]
    assert _counts(organiser) == {"product_frames": 2, "raw_frame_sets": 2, "map": 2}


def test_a_failed_write_deletes_no_sof_file(organiser, monkeypatch) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    monkeypatch.setattr("soxspipe.commonutils.join_sofs._join_set_row", lambda *_a, **_k: 1 / 0)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_B)], first="05:05:00")

    # ACT
    with pytest.raises(ZeroDivisionError):
        organiser._build_join_sofs(f"sof_map_{SESSION}")

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"]


def test_a_join_sof_with_no_raw_frame_sets_row_is_repaired_by_the_next_build(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    organiser.conn.execute("DELETE FROM raw_frame_sets WHERE recipe = 'join'")
    organiser.conn.execute("UPDATE product_frames SET recipe_order = 0 WHERE recipe = 'join'")
    organiser.conn.commit()

    # ACT
    _build(organiser)

    # ASSERT
    assert _counts(organiser) == {"product_frames": 1, "raw_frame_sets": 1, "map": 1}
    assert [row["complete"] for row in _rows(organiser, "raw_frame_sets")] == [1]
    assert [row["recipe_order"] for row in _rows(organiser, "product_frames")] == [len(organiser.sofMapLookup)]


def test_another_sessions_join_sof_is_left_alone(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    otherSof = "20231231T010101_VIS_JOIN_STARE_OTHER.sof"
    _insert(organiser, "product_frames", [{"file": "o.fits", "sof": otherSof, "recipe": "join", "complete": 1}])
    _insert(organiser, "raw_frame_sets", [{"sof": otherSof, "recipe": "join", "complete": 1}])
    organiser._ensure_session_database_objects("other")
    _insert(
        organiser, "sof_map_other", [{"file": "o.fits", "tag": "T", "sof": otherSof, "filepath": "./o", "complete": 1}]
    )
    organiser._ensure_session_database_objects(SESSION)

    # ACT
    _build(organiser)

    # ASSERT
    others = [row for row in _rows(organiser, "product_frames") if row["sof"] == otherSof]
    assert [row["complete"] for row in others] == [1]
    assert [row["complete"] for row in _rows(organiser, "raw_frame_sets") if row["sof"] == otherSof] == [1]
    assert len(_rows(organiser, "sof_map_other", "sof = '" + otherSof + "'")) == 1


def test_a_join_sof_this_session_drops_stays_complete_while_another_session_still_lists_it(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    organiser._ensure_session_database_objects("other")
    _insert(
        organiser,
        "sof_map_other",
        [
            {
                "file": "v.fits",
                "tag": "T",
                "sof": "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof",
                "filepath": "./v",
                "complete": 1,
            }
        ],
    )
    organiser._ensure_session_database_objects(SESSION)
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")

    # ACT
    _build(organiser)

    # ASSERT
    completeBySof = {row["sof"]: row["complete"] for row in _rows(organiser, "product_frames")}
    assert completeBySof["20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"] == 1
    assert completeBySof["20240102T030500_VISNIR_JOIN_STARE_SN2024ABC.sof"] == 1


def test_a_kept_join_sof_has_its_derived_fields_refreshed_but_keeps_its_status(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    organiser.conn.execute(
        f"UPDATE product_frames SET recipe_order = 0, {STATUS_COLUMN} = 'pass' WHERE recipe = 'join'"  # noqa: S608
    )
    organiser.conn.execute(
        "UPDATE raw_frame_sets SET recipe_order = 0, counts = 9, object = 'OLD' WHERE recipe = 'join'"
    )
    organiser.conn.commit()

    # ACT
    _build(organiser)

    # ASSERT
    [product] = _rows(organiser, "product_frames")
    [sets] = _rows(organiser, "raw_frame_sets")
    assert product["recipe_order"] == len(organiser.sofMapLookup)
    assert product[STATUS_COLUMN] == "pass"
    assert (sets["recipe_order"], sets["counts"], sets["object"]) == (len(organiser.sofMapLookup), 1, "SN2024abc")


def test_the_join_row_has_the_product_category_of_a_phase_3_spectrum_new_or_kept(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    [planned] = _rows(organiser, "product_frames")
    organiser.conn.execute("UPDATE product_frames SET `eso pro catg` = 'PHASE3_SPECTRUM' WHERE recipe = 'join'")
    organiser.conn.commit()

    # ACT
    _build(organiser)

    # ASSERT
    [kept] = _rows(organiser, "product_frames")
    assert (planned["eso pro catg"], kept["eso pro catg"]) == ("SCIENCE.SPECTRUM", "SCIENCE.SPECTRUM")


def test_a_kept_join_sof_keeps_the_phase_3_file_name_that_the_join_recipe_gave_its_row(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    phase3Name = "SOXS_VIS_20240102T030500_STARE_ph3.fits"
    organiser.conn.execute(
        "UPDATE product_frames SET file = ?, filepath = ? WHERE recipe = 'join'",
        (phase3Name, f"./reduced/2024-01-01/soxs-join/{phase3Name}"),
    )
    organiser.conn.commit()

    # ACT
    _build(organiser)

    # ASSERT
    [product] = _rows(organiser, "product_frames")
    assert product["file"] == phase3Name
    assert product["filepath"] == f"./reduced/2024-01-01/soxs-join/{phase3Name}"


def test_an_added_observation_does_not_rename_the_join_sofs_of_the_ones_already_built(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    before = sorted(_join_sof_files(organiser))
    _seed_science_sof(organiser, arm="VIS", runs=[(202, TPL_B)], suffix="B")

    # ACT
    _build(organiser)

    # ASSERT
    after = sorted(_join_sof_files(organiser))
    assert before[0] in after
    assert len(after) == 2


def test_a_malformed_first_frame_time_skips_that_sof_with_a_warning_and_joins_the_rest(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], dateObs="2024-01-02T03:05:00; rm -rf")
    _seed_science_sof(organiser, arm="VIS", runs=[(202, TPL_B)], first="05:05:00")

    # ACT
    _build(organiser)

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T050500_VIS_JOIN_STARE_SN2024ABC.sof"]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "date-obs" in warnings[0]
    assert "20240102T030500_VIS_STARE_OBJ_SN2024abc.sof" in warnings[0]


def test_an_arm_filter_selects_only_the_single_arm_join_sofs_of_that_arm_and_says_so(organiser, log) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)], first="03:05:00")
    _seed_science_sof(organiser, arm="NIR", runs=[(101, TPL_A)], first="03:05:11")
    _seed_science_sof(organiser, arm="VIS", runs=[(202, TPL_B)], first="05:05:00")
    _build(organiser)
    collection = _reducer(organiser, log)

    # ACT
    selected = collection.select_sof_files_to_process(recipe="join", reductionTarget="all", arm="VIS")

    # ASSERT
    assert selected["sof"].tolist() == ["20240102T050500_VIS_JOIN_STARE_SN2024ABC.sof"]
    infos = [message for level, message in log.messages if level == "info"]
    assert any("VISNIR" in message and "arm filter" in message for message in infos)


def _other_session_join_sof(
    organiser, sof: str, filepaths: list[str], *, withSetsRow: bool = True, withProductRow: bool = True
) -> None:
    """Give a second session a join SOF that lists `filepaths`, and the shared rows that go with it."""
    if withProductRow:
        _insert(organiser, "product_frames", [{"file": f"{sof}.fits", "sof": sof, "recipe": "join", "complete": 1}])
    if withSetsRow:
        _insert(organiser, "raw_frame_sets", [{"sof": sof, "recipe": "join", "complete": 1}])
    organiser._ensure_session_database_objects("other")
    _insert(
        organiser,
        "sof_map_other",
        [{"file": Path(path).name, "tag": "T", "sof": sof, "filepath": path, "complete": 1} for path in filepaths],
    )
    organiser._ensure_session_database_objects(SESSION)


def test_another_sessions_half_written_join_rows_are_not_deleted_by_this_session(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    otherSof = "20231231T010101_VIS_JOIN_STARE_OTHER.sof"
    _other_session_join_sof(organiser, otherSof, ["./o.fits"], withSetsRow=False)

    # ACT
    _build(organiser)

    # ASSERT
    assert [row["complete"] for row in _rows(organiser, "product_frames", f"sof = '{otherSof}'")] == [1]  # noqa: S608


def test_two_sessions_with_the_same_arms_share_the_name_of_their_join_sof(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    path = "./reduced/2024-01-01/soxs-stare/20240102T030500_VIS_STARE_OBJ_SN2024abc_SPECTRUM.fits"
    _other_session_join_sof(organiser, "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof", [path])

    # ACT
    _build(organiser)

    # ASSERT
    assert list(_join_sof_files(organiser)) == ["20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"]
    assert len(_rows(organiser, "product_frames")) == 1


def test_a_name_another_session_gave_to_other_arms_is_not_taken_by_this_session(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    takenName = "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"
    _other_session_join_sof(organiser, takenName, ["./reduced/other/different-spectrum.fits"])

    # ACT
    _build(organiser)

    # ASSERT
    [name] = _join_sof_files(organiser)
    assert name != takenName
    assert name.startswith("20240102T030500_VIS_JOIN_STARE_SN2024ABC_")
    assert [row["complete"] for row in _rows(organiser, "product_frames", f"sof = '{takenName}'")] == [1]  # noqa: S608


class _RecordingOrganiser:
    """The organiser the reducer opens at the start and end of `reduce`, with nothing behind it."""

    def __init__(self, **_kwargs: object) -> None:
        return None

    def session_refresh(self, **_kwargs: object) -> bool:
        return False

    def get_incomplete_sets_report(self) -> tuple[None, None]:
        return None, None

    def close(self) -> None:
        return None


def test_reduce_all_runs_the_join_sofs_after_the_offset_sofs(organiser, log, monkeypatch, tmp_path) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    _build(organiser)
    organiser.conn.execute(f"UPDATE product_frames SET {STATUS_COLUMN} = 'fail' WHERE recipe = 'join'")  # noqa: S608
    _insert(
        organiser,
        "raw_frame_sets",
        [{"sof": "offset.sof", "recipe": "offset_obj", "recipe_order": 14, "complete": 1}],
    )
    ranRecipes: list[str] = []
    monkeypatch.setattr(commonutils, "data_organiser", _RecordingOrganiser)
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.reducer"),
        "run_recipe",
        lambda _log, recipe, *_a, **_k: ranRecipes.append(recipe),
    )
    collection = _reducer(organiser, log)
    collection.sessionPath = str(tmp_path / "workspace" / "sessions" / SESSION)
    collection.settings = {"workspace-root-dir": str(tmp_path)}
    collection.reductionTarget = "all"
    collection.recipeList = ["offset_obj", "join"]
    collection.overwrite = True
    collection.verbose = False
    collection.quitOnFail = False
    collection.daemon = True

    # ACT
    collection.reduce()

    # ASSERT
    assert ranRecipes == ["offset", "join"]
    skipped = [message for level, message in log.messages if "skipped" in message]
    assert not skipped


def test_a_broken_join_sof_this_session_drops_keeps_its_rows_while_another_session_lists_it(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    brokenSof = "20231231T010101_VIS_JOIN_STARE_OTHER.sof"
    _other_session_join_sof(organiser, brokenSof, ["./o.fits"], withSetsRow=False)
    _insert(
        organiser,
        f"sof_map_{SESSION}",
        [{"file": "o.fits", "tag": "T", "sof": brokenSof, "filepath": "./o.fits", "complete": 1}],
    )

    # ACT
    _build(organiser)

    # ASSERT
    assert len(_rows(organiser, "product_frames", f"sof = '{brokenSof}'")) == 1  # noqa: S608
    assert len(_rows(organiser, "sof_map_other", f"sof = '{brokenSof}'")) == 1  # noqa: S608


def test_a_name_another_session_holds_only_a_set_row_for_is_not_taken_by_this_session(organiser) -> None:
    # ARRANGE
    _seed_science_sof(organiser, arm="VIS", runs=[(101, TPL_A)])
    takenName = "20240102T030500_VIS_JOIN_STARE_SN2024ABC.sof"
    _other_session_join_sof(organiser, takenName, ["./reduced/other/different.fits"], withProductRow=False)

    # ACT
    _build(organiser)

    # ASSERT
    [name] = _join_sof_files(organiser)
    assert name != takenName
