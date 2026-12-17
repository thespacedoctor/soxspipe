"""`soxs-join` joins the merged spectra of one observation into the Phase 3 product, or fails the SOF (DY-2372).

The merged spectra are real files and the products are written through the real writer. The recipe's constructor runs,
and only the boundaries it inherits from `base_recipe` are replaced: the session lookup, the product-path prediction,
the recipe logger and the output directories. The checker is the verdict on every product.
"""

from __future__ import annotations

import sqlite3
from importlib import import_module
from pathlib import Path
from typing import Any

import pytest
import yaml
from astropy.io import fits

import soxspipe.commonutils as commonutils
import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.cli_colour import install_console_colour
from soxspipe.commonutils.join_inputs import JoinInputError
from soxspipe.commonutils.joined_keywords import JoinedKeywordError
from soxspipe.commonutils.phase3_product_writer import Phase3CollisionError, failures_of
from soxspipe.commonutils.phase3_rectified_files import RectifiedFilesError
from soxspipe.recipes import base_recipe, soxs_join
from soxspipe.recipes.soxs_join import JoinFailedError
from tests.factories import TerminalStream, add_console_handler
from tests.factories.join_spectra import SHIPPED_SETTINGS_PATH
from tests.factories.joined_keywords import merged_spectrum_file
from tests.factories.rectified_2d_files import NIR_FLUX, VIS_FLUX, rectified_2d_file

pytestmark = pytest.mark.integration

SHIPPED_SETTINGS = yaml.safe_load(SHIPPED_SETTINGS_PATH.read_text())

SESSION = "base"
SOF_NAME = "20260102T030405_VISNIR_JOIN_STARE_TARGET"
NIGHT_FOLDER = "reduced/2026-01-01"
VIS_FILE = "20260102T030405_VIS_STARE_OBJ_TARGET_SPECTRUM.fits"
NIR_FILE = "20260102T030405_NIR_STARE_OBJ_TARGET_SPECTRUM.fits"
TWO_D_TAGS = ("_UVVIS_2D", "_NIR_2D", "_UVVIS_2D_NOSKYSUB", "_NIR_2D_NOSKYSUB")
# A JOIN THAT NEEDS MORE BINS IN THE SCALE WINDOWS THAN THE ARMS HAVE
UNJOINABLE = {"scale-min-bins": 10**6}


class IsolatedOrganiser:
    """The session lookup `base_recipe.__init__` makes, with no workspace behind it."""

    def __init__(self, **_: object) -> None:
        return None

    def session_list(self, *, silent: bool) -> tuple[str, list[str]]:
        return SESSION, []

    def close(self) -> None:
        return None


@pytest.fixture(name="workspace")
def _workspace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A workspace folder, with the boundaries of `base_recipe.__init__` replaced."""
    root = tmp_path / "workspace"
    productDir = root / "sessions" / SESSION / NIGHT_FOLDER / "soxs-join"
    monkeypatch.setattr(commonutils, "data_organiser", IsolatedOrganiser)
    monkeypatch.setattr(
        toolkit, "predict_product_path", lambda *_, **__: (str(productDir / f"{SOF_NAME}.fits"), "2026-01-01")
    )
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda receivedLog, _: receivedLog)
    monkeypatch.setattr(toolkit, "get_calibrations_path", lambda **_: "calibrations")
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: (str(tmp_path / "qc"), str(productDir)))
    return root


def _arm_path(workspace: Path, file: str) -> Path:
    return workspace / "sessions" / SESSION / NIGHT_FOLDER / "soxs-stare" / file


def _arm_2d_files(workspace: Path, arm: str, skip2d: tuple[str, ...] = (), recipe: str = "stare_obj") -> None:
    """Write the 2D files of an arm and the rows of them and of its merged spectrum, replacing the rows of a run before.

    A stare arm has the sky-subtracted file and the one before sky subtraction, and any other arm only the first.
    ``skip2d`` names the files that get a row and no file on disk (``_2D`` or ``_2D_NOSKYSUB``).
    """
    mergedFile = VIS_FILE if arm == "VIS" else NIR_FILE
    sof = mergedFile.replace("_SPECTRUM.fits", ".sof")
    stem = mergedFile.removesuffix("_SPECTRUM.fits")
    rows = [(mergedFile, f"SCI_SLIT_FLUX_{arm}")]
    kinds = [("_2D", f"SCI_SLIT_FLUX_2D_{arm}", True)]
    if recipe == "stare_obj":
        kinds.append(("_2D_NOSKYSUB", f"SCI_SLIT_FLUX_2D_NOSKYSUB_{arm}", False))
    for suffix, catg, isSkySubtracted in kinds:
        rows.append((f"{stem}{suffix}.fits", catg))
        if suffix not in skip2d:
            rectified_2d_file(_arm_path(workspace, f"{stem}{suffix}.fits"), arm, isSkySubtracted)
    conn = _database(workspace)
    conn.execute("DELETE FROM product_frames WHERE sof = ?", (sof,))
    for file, catg in rows:
        conn.execute(
            "INSERT INTO product_frames (sof, recipe, file, filepath, complete, `eso pro catg`) "
            "VALUES (?, ?, ?, ?, 1, ?)",
            (sof, recipe, file, f"./{NIGHT_FOLDER}/soxs-stare/{file}", catg),
        )
    conn.commit()
    conn.close()


def _write_arm(
    workspace: Path, arm: str, *, skip2d: tuple[str, ...] = (), recipe: str = "stare_obj", **overrides: object
) -> Path:
    """Write the merged spectrum of an arm, with its 2D files and their rows as its recipe leaves them."""
    path = _arm_path(workspace, VIS_FILE if arm == "VIS" else NIR_FILE)
    path.parent.mkdir(parents=True, exist_ok=True)
    merged = merged_spectrum_file(path, arm, **overrides)
    _arm_2d_files(workspace, arm, skip2d, recipe)
    return merged


def _sof(workspace: Path, arms: tuple[str, ...] = ("VIS", "NIR")) -> Path:
    lines = [
        f"./{NIGHT_FOLDER}/soxs-stare/{VIS_FILE if arm == 'VIS' else NIR_FILE} SCI_SLIT_FLUX_{arm}" for arm in arms
    ]
    path = workspace / "sof" / f"{SOF_NAME}.sof"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def _recipe(
    log: Any, workspace: Path, sof: Path, joinSettings: dict[str, Any] | None = None, turnOffMP: bool = True
) -> soxs_join:
    return soxs_join(
        log=log,
        settings={
            **SHIPPED_SETTINGS,
            "soxs-join": {**SHIPPED_SETTINGS["soxs-join"], **(joinSettings or {})},
            "workspace-root-dir": str(workspace),
            "instrument": "soxs",
        },
        inputFrames=str(sof),
        command="soxspipe join sof/join.sof",
        turnOffMP=turnOffMP,
        overwrite=True,
    )


def _run_all(
    log: Any, workspace: Path, arms: tuple[str, ...] = ("VIS", "NIR"), joinSettings: dict[str, Any] | None = None
) -> tuple[list[str], Any]:
    return _recipe(log, workspace, _sof(workspace, arms), joinSettings).produce_product()


def _run(log: Any, workspace: Path, arms: tuple[str, ...] = ("VIS", "NIR")) -> tuple[str, Any]:
    paths, qc = _run_all(log, workspace, arms)
    return paths[0], qc


def _products(workspace: Path) -> list[str]:
    folder = workspace / "sessions" / SESSION / NIGHT_FOLDER / "soxs-join"
    return sorted(path.name for path in folder.glob("*")) if folder.exists() else []


def test_the_recipe_is_the_soxs_join_recipe_of_the_base_recipe(log: Any, workspace: Path) -> None:
    # ACT
    recipe = _recipe(log, workspace, _sof(workspace))

    # ASSERT
    assert isinstance(recipe, base_recipe)
    assert recipe.recipeName == "soxs-join"
    assert recipe.sofName == SOF_NAME
    assert ("print", "\nRecipe Command: soxspipe join sof/join.sof") in log.messages


@pytest.mark.usefixtures("colour_allowed")
def test_the_recipe_command_at_the_start_is_coloured_on_the_terminal_only(file_logger: Any, workspace: Path) -> None:
    # ARRANGE
    logger, logPath = file_logger
    console = TerminalStream(isTerminal=True)
    add_console_handler(logger, console)
    install_console_colour(logger)

    # ACT
    _recipe(logger, workspace, _sof(workspace))

    # ASSERT
    assert "\n\x1b[33mRecipe Command:\x1b[0m \x1b[1;36msoxspipe join sof/join.sof\x1b[0m\n" in console.getvalue()
    assert "\nRecipe Command: soxspipe join sof/join.sof\n" in logPath.read_text(encoding="utf-8")


def test_two_good_arms_give_a_joined_product_with_a_preview_that_passes_the_checker(log: Any, workspace: Path) -> None:
    # ARRANGE
    vis, nir = _write_arm(workspace, "VIS"), _write_arm(workspace, "NIR")

    # ACT
    productPath, qc = _run(log, workspace)

    # ASSERT
    assert Path(productPath).name.startswith("SOXS_2")
    assert "VIS" not in Path(productPath).name
    stem = Path(productPath).stem
    assert _products(workspace) == sorted(
        [Path(productPath).name, f"{stem}_preview.png", *(f"{stem}{tag}.fits" for tag in TWO_D_TAGS)]
    )
    assert failures_of(productPath, [vis, nir]) == []
    assert set(qc["qc_flag"]) == {"pass"}


def test_the_joined_product_records_the_nir_scale_as_a_qc_row(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")

    # ACT
    _, qc = _run(log, workspace)

    # ASSERT
    assert "NIR SCALE" in set(qc["qc_name"])


@pytest.mark.parametrize("good", ["VIS", "NIR"])
def test_a_missing_arm_gives_the_single_arm_product_of_the_other_and_a_warning(
    log: Any, workspace: Path, good: str
) -> None:
    # ARRANGE
    arm = _write_arm(workspace, good)

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    assert Path(productPath).name.startswith(f"SOXS_{good}_2")
    assert failures_of(productPath, [arm]) == []
    assert [message for level, message in log.messages if level == "warning" and "was not found" in message]


def test_a_sof_with_no_good_arm_fails_and_writes_no_file(log: Any, workspace: Path) -> None:
    # ACT / ASSERT
    with pytest.raises(JoinFailedError, match="no good arm"):
        _run(log, workspace)
    assert _products(workspace) == []


def test_an_unreadable_sof_fails(log: Any, workspace: Path) -> None:
    # ARRANGE
    sof = workspace / "sof" / f"{SOF_NAME}.sof"
    sof.parent.mkdir(parents=True)
    sof.write_text("\n")

    # ACT / ASSERT
    with pytest.raises(JoinInputError, match="no merged spectrum"):
        _recipe(log, workspace, sof).produce_product()


def test_a_bad_exposure_time_on_one_arm_falls_back_and_the_checker_decides_its_single_arm_product(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR", EXPTIME=0.0)

    # ACT / ASSERT
    with pytest.raises(JoinFailedError, match="EXPTIME is 0.0"):
        _run_all(log, workspace)
    names = _products(workspace)
    assert "SOXS_NIR_20260102T030405_STARE_ph3_FAILED.fits" in names
    assert "SOXS_VIS_20260102T030405_STARE_ph3.fits" in names


def test_two_good_arms_that_cannot_be_joined_write_the_single_arm_products_and_pass_the_sof(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    vis, nir = _write_arm(workspace, "VIS"), _write_arm(workspace, "NIR")

    # ACT
    paths, qc = _run_all(log, workspace, joinSettings=UNJOINABLE)

    # ASSERT
    assert [Path(path).name[:11] for path in paths] == ["SOXS_VIS_20", "SOXS_NIR_20"]
    assert failures_of(paths[0], [vis]) == []
    assert failures_of(paths[1], [nir]) == []
    assert "fail" not in set(qc["qc_flag"])
    for path in paths:
        stem = Path(path).stem
        assert _copies(path) == [f"{stem}_2D.fits", f"{stem}_2D_NOSKYSUB.fits"]
        assert Path(path.replace(".fits", "_preview.png")).exists()


def test_the_fallback_products_are_the_files_that_a_single_arm_run_writes(log: Any, workspace: Path) -> None:
    # ARRANGE: THE SINGLE-ARM FILES OF EACH ARM, WRITTEN BY A RUN WITH ONLY THAT ARM IN THE SOF
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")
    expected = sorted(name for arm in ("VIS", "NIR") for name in _single_arm_files(log, workspace, arm))
    for path in (workspace / "sessions" / SESSION / NIGHT_FOLDER / "soxs-join").glob("*"):
        path.unlink()

    # ACT
    _run_all(log, workspace, joinSettings=UNJOINABLE)

    # ASSERT
    assert _products(workspace) == expected


def _single_arm_files(log: Any, workspace: Path, arm: str) -> list[str]:
    """The names of the files that a run with only one arm in the SOF writes."""
    before = set(_products(workspace))
    _run_all(log, workspace, arms=(arm,))
    return sorted(set(_products(workspace)) - before)


def test_the_fallback_logs_a_warning_that_gives_the_join_error(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")

    # ACT
    _run_all(log, workspace, joinSettings=UNJOINABLE)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    [fallback] = [message for message in warnings if "cannot be joined" in message]
    assert "single-arm product" in fallback
    assert "good bins in the scale windows" in fallback


def test_the_fallback_adds_no_header_card_and_no_qc_row(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")

    # ACT
    paths, qc = _run_all(log, workspace, joinSettings=UNJOINABLE)

    # ASSERT
    assert not {"NIR SCALE", "NIR SCALE ERR"} & set(qc["qc_name"])
    for path in paths:
        header = fits.getheader(path, 0)
        assert not [keyword for keyword in header if "QC" in keyword and "SCALE" in keyword]
        assert not [keyword for keyword in header if "FALLBACK" in keyword or "JOIN" in keyword]


def test_the_fallback_gives_each_product_a_row_in_the_database_and_keeps_the_single_arm_product_of_a_retired_sof(
    log: Any, workspace: Path
) -> None:
    # ARRANGE: THE VIS SINGLE-ARM PRODUCT OF A RETIRED JOIN SOF IS THE FILE THAT THE FALLBACK WRITES AGAIN
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")
    conn = _database(workspace)
    visPath, _ = _run(log, workspace, arms=("VIS",))
    _join_row(conn, "20260102T030405_VIS_JOIN_STARE_TARGET.sof", Path(visPath).name, complete=0)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")

    # ACT
    paths, _ = _run_all(log, workspace, joinSettings=UNJOINABLE)

    # ASSERT
    assert Path(visPath).exists()
    assert all(Path(path).exists() for path in paths)
    joinRows = conn.execute("SELECT file FROM product_frames WHERE recipe = 'join' AND sof = ?", (f"{SOF_NAME}.sof",))
    assert sorted(row[0] for row in joinRows) == sorted(Path(path).name for path in paths)
    assert conn.execute(
        "SELECT count(*) FROM product_frames WHERE sof = '20260102T030405_VIS_JOIN_STARE_TARGET.sof'"
    ).fetchone() == (1,)


def test_arms_in_different_wavelength_frames_fall_back_and_the_checker_decides_each_single_arm_product(
    log: Any, workspace: Path
) -> None:
    # ARRANGE: THE PHASE 3 CHECKER ACCEPTS ONLY A BARYCENTRIC SPECTRUM, SO THE TOPOCENTRIC VIS PRODUCT FAILS
    _write_arm(workspace, "VIS", SPECSYS="TOPOCENT")
    _write_arm(workspace, "NIR", SPECSYS="BARYCENT")

    # ACT / ASSERT
    with pytest.raises(JoinFailedError, match="SPECSYS is 'TOPOCENT'"):
        _run_all(log, workspace)
    names = _products(workspace)
    assert "SOXS_VIS_20260102T030405_STARE_ph3_FAILED.fits" in names
    assert "SOXS_NIR_20260102T030405_STARE_ph3.fits" in names
    assert [message for level, message in log.messages if level == "warning" and "wavelength frames" in message]


def test_two_good_arms_of_two_observations_that_cannot_be_joined_fail_the_sof_and_write_no_product(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR", **{"ESO TPL START": "2026-01-02T09:09:09"})

    # ACT / ASSERT
    with pytest.raises(JoinedKeywordError, match="not of one observation"):
        _run_all(log, workspace, joinSettings=UNJOINABLE)
    assert _products(workspace) == []


def test_two_good_arms_that_the_fallback_cannot_write_fail_the_sof(log: Any, workspace: Path) -> None:
    # ARRANGE: THE FALLBACK PRODUCTS NEED THE 2D FILES OF EACH ARM, AND THE NIR ONES ARE NOT ON DISK
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR", skip2d=("_2D",))

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="NIR"):
        _run_all(log, workspace, joinSettings=UNJOINABLE)
    assert _products(workspace) == []


def test_a_product_that_fails_the_checker_is_renamed_failed_and_fails_the_sof(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", TEXPTIME=99999.0)

    # ACT / ASSERT
    with pytest.raises(JoinFailedError, match="TEXPTIME"):
        _run(log, workspace, arms=("VIS",))
    [failed] = [name for name in _products(workspace) if name.endswith(".fits") and "_2D" not in name]
    assert failed.endswith("_ph3_FAILED.fits")


def test_a_failed_product_takes_the_2d_files_beside_it_along_with_the_failed_name(log: Any, workspace: Path) -> None:
    # ARRANGE: A GOOD RUN, THEN THE SAME OBSERVATION RE-REDUCED INTO A FAILING PRODUCT WITH ITS 2D FILES BESIDE IT
    _write_arm(workspace, "VIS")
    productPath, _ = _run(log, workspace, arms=("VIS",))
    stem = Path(productPath).stem
    twoDNames = [f"{stem}_2D.fits", f"{stem}_2D_NOSKYSUB.fits"]
    for name in twoDNames:
        (Path(productPath).parent / name).write_bytes(b"a 2d spectrum")
    _write_arm(workspace, "VIS", TEXPTIME=99999.0)

    # ACT
    with pytest.raises(JoinFailedError, match="TEXPTIME"):
        _run(log, workspace, arms=("VIS",))

    # ASSERT
    assert _products(workspace) == sorted(
        [f"{stem}_FAILED.fits", *(name.replace("_ph3_2D", "_ph3_FAILED_2D") for name in twoDNames)]
    )


def test_a_product_that_fails_again_beside_an_earlier_failed_set_reports_the_checker_and_the_refusal(
    log: Any, workspace: Path
) -> None:
    # ARRANGE: A GOOD RUN, THE FILES OF AN EARLIER FAILURE BESIDE IT, THEN THE SAME OBSERVATION FAILING AGAIN
    _write_arm(workspace, "VIS")
    productPath, _ = _run(log, workspace, arms=("VIS",))
    earlier = Path(productPath).with_name(f"{Path(productPath).stem}_FAILED.fits")
    earlier.write_bytes(b"from an earlier failure")
    _write_arm(workspace, "VIS", TEXPTIME=99999.0)

    # ACT
    with pytest.raises(JoinFailedError) as error:
        _run(log, workspace, arms=("VIS",))

    # ASSERT
    assert "TEXPTIME" in str(error.value)
    assert "already exists" in str(error.value)
    assert f"{Path(productPath).name} is still on disk" in str(error.value)
    assert "remove it" in str(error.value)
    assert earlier.read_bytes() == b"from an earlier failure"


def test_a_failing_product_in_a_product_folder_that_is_a_symlink_is_not_renamed_and_the_error_says_so(
    log: Any, workspace: Path
) -> None:
    # ARRANGE: THE JOIN FOLDER IS A LINK TO ANOTHER FOLDER BELOW THE SAME REDUCED FOLDER
    folder = workspace / "sessions" / SESSION / NIGHT_FOLDER
    (folder / "real_join").mkdir(parents=True)
    (folder / "soxs-join").symlink_to(folder / "real_join", target_is_directory=True)
    _write_arm(workspace, "VIS", TEXPTIME=99999.0)

    # ACT
    with pytest.raises(JoinFailedError) as error:
        _run(log, workspace, arms=("VIS",))

    # ASSERT
    assert "TEXPTIME" in str(error.value)
    assert "symbolic link" in str(error.value)
    assert [path.name for path in (folder / "real_join").glob("*_ph3.fits")]
    assert not list((folder / "real_join").glob("*_FAILED*"))


def test_a_product_of_another_observation_under_the_same_name_fails_the_sof_and_stays_as_it_was(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    productPath, _ = _run(log, workspace, arms=("VIS",))
    before = Path(productPath).read_bytes()
    _write_arm(workspace, "VIS", PROV1="SOXS.2026-01-02T09:09:09.999")

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError):
        _run(log, workspace, arms=("VIS",))
    assert Path(productPath).read_bytes() == before


def test_the_same_observation_reduced_again_replaces_its_product(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    productPath, _ = _run(log, workspace, arms=("VIS",))
    _write_arm(workspace, "VIS", SPEC_RES=1234)

    # ACT
    again, _ = _run(log, workspace, arms=("VIS",))

    # ASSERT
    assert again == productPath
    assert fits.getheader(again, 0)["SPEC_RES"] == 1234


def _database(workspace: Path) -> sqlite3.Connection:
    """The workspace database with the rows the join recipe reads and writes, made when it is not there yet."""
    conn = sqlite3.connect(workspace / "soxspipe.db")
    conn.execute(
        "CREATE TABLE IF NOT EXISTS product_frames (uuid INTEGER PRIMARY KEY AUTOINCREMENT, sof TEXT, recipe TEXT, "
        "file TEXT, filepath TEXT, complete INTEGER, `eso pro catg` TEXT, status_base TEXT, error_message TEXT)"
    )
    conn.execute(
        "CREATE TABLE IF NOT EXISTS quality_control "
        "(sof_name TEXT, qc_name TEXT, qc_flag TEXT, qc_order TEXT, qc_value TEXT)"
    )
    return conn


def _join_row(conn: sqlite3.Connection, sof: str, file: str, complete: int = 1) -> None:
    filepath = f"./{NIGHT_FOLDER}/soxs-join/{file}"
    conn.execute(
        "INSERT INTO product_frames (sof, recipe, file, filepath, complete) VALUES (?, 'join', ?, ?, ?)",
        (sof, file, filepath, complete),
    )
    conn.commit()


def test_the_join_row_of_the_database_takes_the_phase_3_name_of_the_product(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")
    conn = _database(workspace)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    row = conn.execute("SELECT file, filepath FROM product_frames WHERE recipe = 'join'").fetchone()
    assert row == (Path(productPath).name, f"./{NIGHT_FOLDER}/soxs-join/{Path(productPath).name}")


def test_two_uncalibrated_arms_give_two_products_that_each_have_a_row_in_the_database(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", FLUXCAL="UNCALIBRATED")
    _write_arm(workspace, "NIR", FLUXCAL="UNCALIBRATED")
    conn = _database(workspace)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")

    # ACT
    paths, _ = _run_all(log, workspace)

    # ASSERT
    names = [Path(path).name for path in paths]
    assert len(names) == 2
    joinRows = conn.execute("SELECT file FROM product_frames WHERE recipe = 'join'")
    assert sorted(row[0] for row in joinRows) == sorted(names)
    assert all(Path(path).exists() for path in paths)


def test_an_arm_whose_sof_failed_in_the_database_is_a_failed_arm(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")
    conn = _database(workspace)
    conn.execute("UPDATE product_frames SET status_base = 'fail' WHERE file = ?", (NIR_FILE,))
    conn.commit()

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    assert Path(productPath).name.startswith("SOXS_VIS_2")


def test_a_joined_product_removes_the_single_arm_product_that_its_retired_join_sof_made(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    _write_arm(workspace, "NIR")
    conn = _database(workspace)
    orphanPath, _ = _run(log, workspace, arms=("VIS",))
    _join_row(conn, "20260102T030405_VIS_JOIN_STARE_TARGET.sof", Path(orphanPath).name, complete=0)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    assert not Path(orphanPath).exists()
    assert not Path(orphanPath.replace(".fits", "_preview.png")).exists()
    joinSofs = conn.execute("SELECT sof FROM product_frames WHERE recipe = 'join'")
    assert [row[0] for row in joinSofs] == [f"{SOF_NAME}.sof"]
    assert Path(productPath).exists()


def test_a_header_value_over_68_characters_fails_the_sof_and_writes_no_product(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", OBJECT="A VERY LONG TARGET NAME " * 3)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="68"):
        _run(log, workspace, arms=("VIS",))
    assert _products(workspace) == []


def _copies(path: str) -> list[str]:
    """The names of the 2D copies beside a product, from the ``ASSON`` cards of its header."""
    header = fits.getheader(path, 0)
    return [header[key] for key in header if key.startswith("ASSON") and key != "ASSON1"]


def test_a_joined_stare_product_copies_the_2d_files_of_both_arms_and_scales_the_nir_ones(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    vis, nir = _write_arm(workspace, "VIS"), _write_arm(workspace, "NIR")

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    stem = Path(productPath).stem
    names = _copies(productPath)
    assert names == [f"{stem}_{field}{tag}.fits" for tag in ("_2D", "_2D_NOSKYSUB") for field in ("UVVIS", "NIR")]
    assert _products(workspace) == sorted([Path(productPath).name, f"{stem}_preview.png", *names])
    header = fits.getheader(productPath, 0)
    folder = Path(productPath).parent
    assert fits.getdata(folder / names[0], "FLUX")[1, 1] == pytest.approx(VIS_FLUX)
    assert fits.getdata(folder / names[1], "FLUX")[1, 1] == pytest.approx(NIR_FLUX * header["ESO QC NIR SCALE"])
    assert fits.getheader(folder / names[1], 0)["ORIGFILE"] == names[1]
    assert failures_of(productPath, [vis, nir]) == []


def test_a_joined_nod_product_copies_only_the_sky_subtracted_2d_file_of_each_arm(log: Any, workspace: Path) -> None:
    # ARRANGE
    vis, nir = _write_arm(workspace, "VIS", recipe="nod_obj"), _write_arm(workspace, "NIR", recipe="nod_obj")
    sof = _sof(workspace)
    sof.rename(sof.with_name(sof.name.replace("_STARE_", "_NOD_")))

    # ACT
    productPath, _ = _recipe(log, workspace, sof.with_name(sof.name.replace("_STARE_", "_NOD_"))).produce_product()
    path = productPath[0]

    # ASSERT
    stem = Path(path).stem
    assert _copies(path) == [f"{stem}_UVVIS_2D.fits", f"{stem}_NIR_2D.fits"]
    assert failures_of(path, [vis, nir]) == []


def test_a_single_arm_product_copies_only_the_2d_files_of_its_own_arm(log: Any, workspace: Path) -> None:
    # ARRANGE
    nir = _write_arm(workspace, "NIR")
    _arm_2d_files(workspace, "VIS")

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    stem = Path(productPath).stem
    assert _copies(productPath) == [f"{stem}_2D.fits", f"{stem}_2D_NOSKYSUB.fits"]
    folder = Path(productPath).parent
    assert fits.getdata(folder / f"{stem}_2D.fits", "FLUX")[1, 1] == pytest.approx(NIR_FLUX)
    assert failures_of(productPath, [nir]) == []


def test_two_uncalibrated_arms_give_each_product_the_2d_files_of_its_own_arm(log: Any, workspace: Path) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", FLUXCAL="UNCALIBRATED")
    _write_arm(workspace, "NIR", FLUXCAL="UNCALIBRATED")

    # ACT
    paths, _ = _run_all(log, workspace)

    # ASSERT
    assert len(paths) == 2
    for path in paths:
        stem = Path(path).stem
        assert _copies(path) == [f"{stem}_2D.fits", f"{stem}_2D_NOSKYSUB.fits"]


@pytest.mark.parametrize("skip", ["_2D", "_2D_NOSKYSUB"])
def test_a_2d_file_that_is_not_on_disk_fails_the_sof_and_writes_no_file(log: Any, workspace: Path, skip: str) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", skip2d=(skip,))

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="not found"):
        _run(log, workspace, arms=("VIS",))
    assert _products(workspace) == []


def test_a_stare_arm_that_the_database_gives_no_unsubtracted_2d_row_fails_the_sof_and_writes_no_file(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    conn = _database(workspace)
    conn.execute("DELETE FROM product_frames WHERE `eso pro catg` = 'SCI_SLIT_FLUX_2D_NOSKYSUB_VIS'")
    conn.commit()

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="SCI_SLIT_FLUX_2D_NOSKYSUB_VIS"):
        _run(log, workspace, arms=("VIS",))
    assert _products(workspace) == []


def test_a_missing_2d_file_of_the_second_product_fails_the_sof_before_the_first_product_is_written(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS", FLUXCAL="UNCALIBRATED")
    _write_arm(workspace, "NIR", FLUXCAL="UNCALIBRATED", skip2d=("_2D",))

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="NIR"):
        _run_all(log, workspace)
    assert _products(workspace) == []


def test_a_workspace_with_no_database_fails_the_sof_because_the_2d_files_cannot_be_found(
    log: Any, workspace: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    (workspace / "soxspipe.db").unlink()

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="no database"):
        _run(log, workspace, arms=("VIS",))
    assert _products(workspace) == []


def test_a_product_folder_that_leads_outside_the_reduced_folder_fails_the_sof_and_writes_no_file(
    log: Any, workspace: Path, tmp_path: Path
) -> None:
    # ARRANGE
    _write_arm(workspace, "VIS")
    outside = tmp_path / "outside"
    outside.mkdir()
    folder = workspace / "sessions" / SESSION / NIGHT_FOLDER / "soxs-join"
    folder.parent.mkdir(parents=True, exist_ok=True)
    folder.symlink_to(outside)

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="reduced folder"):
        _run(log, workspace, arms=("VIS",))
    assert list(outside.iterdir()) == []


def _sof_state(conn: sqlite3.Connection) -> tuple[str | None, str | None] | None:
    """The status of the session and the error message that the database holds for the join SOF."""
    return conn.execute(
        "SELECT status_base, error_message FROM product_frames WHERE sof = ? AND recipe = 'join'",
        (f"{SOF_NAME}.sof",),
    ).fetchone()


@pytest.mark.parametrize(
    "failsOn",
    [
        pytest.param("_ph3_FAILED.fits", id="the-product-last-after-the-2d-files-were-renamed"),
        pytest.param("_FAILED", id="the-first-file-nothing-renamed-yet"),
    ],
)
def test_a_rename_that_fails_fails_the_sof_logs_the_error_and_keeps_every_file_name(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, failsOn: str
) -> None:
    # ARRANGE: A GOOD RUN WITH 2D FILES BESIDE IT, THEN THE SAME OBSERVATION FAILING THE CHECKER WITH A RENAME TO A
    # _FAILED NAME REFUSED, EITHER FOR THE PRODUCT ITSELF (THE LAST FILE) OR FOR EVERY FILE (THE FIRST ONE FAILS)
    _write_arm(workspace, "VIS")
    conn = _database(workspace)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")
    productPath, _ = _run(log, workspace, arms=("VIS",))
    for suffix in ("_2D.fits", "_2D_NOSKYSUB.fits"):
        (Path(productPath).parent / f"{Path(productPath).stem}{suffix}").write_bytes(b"a 2d spectrum")
    before = _products(workspace)
    _write_arm(workspace, "VIS", TEXPTIME=99999.0)
    realRename = Path.rename

    def failing_rename(source: Path, target: Path) -> Path:
        if failsOn in target.name:
            raise OSError("disk full")
        return realRename(source, target)

    monkeypatch.setattr(Path, "rename", failing_rename)

    # ACT: THE SESSION DATABASE IS OPENED BY base_recipe ONLY WHEN MULTIPROCESSING IS ON, SO THE RUN KEEPS IT ON
    with pytest.raises(JoinFailedError) as error:
        _recipe(log, workspace, _sof(workspace, ("VIS",)), turnOffMP=False).produce_product()

    # ASSERT
    assert "TEXPTIME" in str(error.value)
    assert "_FAILED rename failed with disk full" in str(error.value)
    assert "except those named here: none" in str(error.value)
    assert "is still on disk although it failed" in str(error.value)
    assert _products(workspace) == before
    assert any(level == "error" and "rename of" in text and "disk full" in text for level, text in log.messages)
    state = _sof_state(conn)
    assert state is not None
    status, message = state
    assert status == "fail"
    assert "disk full" in message


def test_a_name_collision_on_the_second_of_two_uncalibrated_products_writes_no_file(log: Any, workspace: Path) -> None:
    # ARRANGE: THE NIR PRODUCT OF ANOTHER OBSERVATION HOLDS THE NAME OF THE SECOND PRODUCT
    _write_arm(workspace, "NIR", FLUXCAL="UNCALIBRATED")
    conn = _database(workspace)
    _join_row(conn, f"{SOF_NAME}.sof", f"{SOF_NAME}.fits")
    nirPath, _ = _run(log, workspace, arms=("NIR",))
    before = {name: (Path(nirPath).parent / name).read_bytes() for name in _products(workspace)}
    _write_arm(workspace, "VIS", FLUXCAL="UNCALIBRATED")
    _write_arm(workspace, "NIR", FLUXCAL="UNCALIBRATED", PROV1="SOXS.2026-01-02T09:09:09.999")

    # ACT
    with pytest.raises(Phase3CollisionError, match="already exists"):
        _run_all(log, workspace)

    # ASSERT
    assert {name: (Path(nirPath).parent / name).read_bytes() for name in _products(workspace)} == before
    assert [row[0] for row in conn.execute("SELECT file FROM product_frames WHERE recipe = 'join'")] == [
        Path(nirPath).name
    ]


VIS_JOIN_CARD = "ESO QC ORDER JOIN WAVE 4-1"
NIR_JOIN_CARD = "ESO QC ORDER JOIN WAVE 12-11"
VIS_JOIN_NM = 745.0
NIR_JOIN_NM = 850.0


@pytest.fixture(name="writtenJoins")
def _written_joins(monkeypatch: pytest.MonkeyPatch) -> list[tuple[tuple[str, ...], tuple[float, ...]]]:
    """The arms and ``orderJoins`` of each product that the recipe writes, as the writer gets them."""
    joinModule = import_module("soxspipe.recipes.soxs_join")
    seen: list[tuple[tuple[str, ...], tuple[float, ...]]] = []
    realWriter = joinModule.write_phase3_product

    def spy(product: Any, *args: Any, **kwargs: Any) -> Path:
        seen.append((tuple(product.arms), tuple(kwargs["orderJoins"])))
        return realWriter(product, *args, **kwargs)

    monkeypatch.setattr(joinModule, "write_phase3_product", spy)
    return seen


def test_a_joined_product_gets_the_order_joins_of_both_arm_headers_in_wavelength_order(
    log: Any, workspace: Path, writtenJoins: list[Any]
) -> None:
    # ARRANGE
    vis = _write_arm(workspace, "VIS", **{VIS_JOIN_CARD: VIS_JOIN_NM})
    nir = _write_arm(workspace, "NIR", **{NIR_JOIN_CARD: NIR_JOIN_NM})

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    assert writtenJoins == [(("VIS", "NIR"), (VIS_JOIN_NM, NIR_JOIN_NM))]
    assert failures_of(productPath, [vis, nir]) == []


def test_a_single_arm_product_gets_the_order_joins_of_its_own_arm_only(
    log: Any, workspace: Path, writtenJoins: list[Any]
) -> None:
    # ARRANGE
    _write_arm(workspace, "NIR", **{NIR_JOIN_CARD: NIR_JOIN_NM})

    # ACT
    _run(log, workspace)

    # ASSERT
    assert writtenJoins == [(("NIR",), (NIR_JOIN_NM,))]


def test_arms_reduced_before_the_joins_were_saved_give_a_product_with_no_order_joins(
    log: Any, workspace: Path, writtenJoins: list[Any]
) -> None:
    # ARRANGE
    vis, nir = _write_arm(workspace, "VIS"), _write_arm(workspace, "NIR")

    # ACT
    productPath, _ = _run(log, workspace)

    # ASSERT
    assert writtenJoins == [(("VIS", "NIR"), ())]
    assert failures_of(productPath, [vis, nir]) == []
