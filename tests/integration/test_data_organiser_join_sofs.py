"""The data organiser writes one `soxs-join` SOF per observation from `product_frames` (DY-2370).

The workspace database is synthetic: raw frames, science products and the session SOF map are inserted directly, and
`_build_join_sofs` plans and writes the join SOFs from them.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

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
    built._select_instrument(inst="SOXS")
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
) -> str:
    """Add one complete science SOF, its raw frames and its merged spectrum, and return the SOF name."""
    stem = f"20240102T{first.replace(':', '')}_{arm}_{recipe.upper()}_{objectName}"
    sof = f"{stem}.sof"
    product = f"{stem}_SPECTRUM.fits"
    frames = [
        {
            "file": f"{stem}-{index}.fits",
            "filepath": f"./raw/2024-01-01/{stem}-{index}.fits",
            "eso obs id": obsId,
            "eso tpl start": tplStart,
            "date-obs": f"2024-01-02T{first}.{index:03d}",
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
    for arm in ("VIS", "NIR"):
        _seed_science_sof(organiser, arm=arm, runs=[(101, TPL_A)], recipe="nod_obj", folder="soxs-stare", tech=NOD_TECH)

    # ACT
    _build(organiser)

    # ASSERT
    files = _join_sof_files(organiser)
    assert list(files) == ["20240102T030500_VISNIR_JOIN_NOD_SN2024ABC.sof"]
    assert all("/soxs-stare/" in line[0] for line in next(iter(files.values())))
    assert _rows(organiser, "product_frames")[0]["eso pro tech"] == NOD_TECH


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
    organiser.instrument = "XSH"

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
