"""Integration contracts for isolated data-organiser workspaces."""

from __future__ import annotations

import importlib
import os
import shutil
import sqlite3
import stat
from pathlib import Path

import pandas as pd
import pytest
from astropy.io import fits
from astropy.time import Time

import soxspipe.commonutils
from soxspipe.commonutils import data_organiser, keyword_lookup, toolkit
from soxspipe.commonutils.data_organiser import (
    _harvest_fits_headers,
    _UnsafePathError,
)
from tests.factories import (
    harvestable_raw_fits,
    lzw_compressed_fits,
    raw_fits,
    workspace_layout,
    workspace_organiser,
)

pytestmark = pytest.mark.integration


def _organiser_header_keywords(log) -> tuple[object, list[str]]:
    kw = keyword_lookup(log=log, instrument="soxs").get
    aliases = [
        "MJDOBS",
        "DATE_OBS",
        "SEQ_ARM",
        "DPR_CATG",
        "DPR_TECH",
        "DPR_TYPE",
        "PRO_CATG",
        "PRO_TECH",
        "PRO_TYPE",
        "EXPTIME",
        "EXPTIME2",
        "WIN_BINX",
        "WIN_BINY",
        "DET_READ_SPEED",
        "TPL_ID",
        "ACFW_ID",
        "DET",
        "ABSROT",
    ]
    return kw, ["file", *(kw(alias).lower() for alias in aliases)]


def test_header_harvest_filters_incomplete_fits_and_derives_night_metadata(tmp_path, log, capsys) -> None:
    """Use real FITS headers and ignore frames missing mandatory DPR metadata."""
    validPath = harvestable_raw_fits(tmp_path / "valid.fits")
    invalidPath = harvestable_raw_fits(tmp_path / "invalid.fits", includeDprType=False)
    kw, keywords = _organiser_header_keywords(log)

    harvested = _harvest_fits_headers(
        batch=[str(validPath), str(invalidPath)],
        log=log,
        pathToDirectory=str(tmp_path),
        keywords=keywords,
        filterKeys=[
            "mjd-obs",
            "eso dpr catg",
            "eso dpr tech",
            "eso dpr type",
            "exptime",
        ],
        instrument="soxs",
        kw=kw,
    )

    assert len(harvested.index) == 1
    assert Path(harvested.loc[0, "file"]).name == "valid.fits"
    assert harvested.loc[0, "night start date"] == "2024-01-02"
    assert harvested.loc[0, "mjd-date"] == "2024-01-02"
    assert harvested.loc[0, "binning"] == "1x2"
    assert harvested.loc[0, "rospeed"] == 2
    assert harvested.loc[0, "filepath"] == "--"
    assert "missing DPR keywords" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("observationTime", "expectedNightDate"),
    [
        ("2024-01-02T14:59:59", "2024-01-01"),
        ("2024-01-02T15:00:01", "2024-01-02"),
    ],
)
def test_header_harvest_and_toolkit_share_the_night_boundary(tmp_path, log, observationTime, expectedNightDate) -> None:
    """Both night-date routes apply the shared 15:00 UTC boundary."""
    framePath = harvestable_raw_fits(tmp_path / "boundary.fits")
    observation = Time(observationTime, scale="utc")
    with fits.open(framePath, mode="update") as hdus:
        hdus[0].header["MJD-OBS"] = observation.mjd
    kw, keywords = _organiser_header_keywords(log)

    harvested = _harvest_fits_headers(
        batch=[str(framePath)],
        log=log,
        pathToDirectory=str(tmp_path),
        keywords=keywords,
        filterKeys=["mjd-obs", "eso dpr catg", "eso dpr tech", "eso dpr type", "exptime"],
        instrument="soxs",
        kw=kw,
    )

    toolkitNightDate = toolkit.start_night_date(observation)
    assert toolkitNightDate == expectedNightDate
    assert harvested.loc[0, "night start date"] == toolkitNightDate


def test_header_harvest_keeps_each_name_when_two_entries_share_a_basename(tmp_path, log) -> None:
    """Two linked frames from different folders keep their own workspace-relative names."""
    for folder in ("a", "b"):
        (tmp_path / folder).mkdir()
        harvestable_raw_fits(tmp_path / folder / "x.fits")
    kw, keywords = _organiser_header_keywords(log)

    harvested = _harvest_fits_headers(
        batch=["./a/x.fits", "./b/x.fits"],
        log=log,
        pathToDirectory=str(tmp_path),
        keywords=keywords,
        filterKeys=["mjd-obs", "eso dpr catg", "eso dpr tech", "eso dpr type", "exptime"],
        instrument="soxs",
        kw=kw,
    )

    assert sorted(harvested["file"]) == ["./a/x.fits", "./b/x.fits"]


def test_directory_table_returns_empty_contract_when_no_fits_exist(tmp_path, log) -> None:
    """Return the established all-None result for an empty workspace scan."""
    organiser = workspace_organiser(tmp_path, log=log)

    result = organiser._create_directory_table(str(Path(organiser.rootDir)), organiser.filterKeywords)

    assert result == (None, None, None)


def test_directory_table_rejects_mixed_instruments(tmp_path, log) -> None:
    """Fail before indexing when one directory mixes SOXS and XSH frames."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    raw_fits(rootPath / "soxs.fits", instrument="soxs")
    raw_fits(rootPath / "xsh.fits", instrument="xsh")

    with pytest.raises(AssertionError):
        organiser._create_directory_table(str(rootPath), organiser.filterKeywords)

    assert any(level == "error" and "mix of instruments" in message for level, message in log.messages)


@pytest.mark.parametrize("reverseListing", [False, True], ids=["forward", "reverse"])
def test_directory_table_takes_the_frames_that_sort_first_whatever_the_listing_order(
    tmp_path, log, monkeypatch, reverseListing
) -> None:
    """A capped scan always takes the same frames, so a run is reproducible across filesystems (DY-48)."""
    # ARRANGE
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    for name in ["c.fits", "a.fits", "b.fits"]:
        harvestable_raw_fits(rootPath / name)
    # THE TABLE HOLDS PATHS RELATIVE TO THE WORKSPACE ROOT, AS `prepare` RUNS FROM THERE
    monkeypatch.chdir(rootPath)
    realScandir = os.scandir
    monkeypatch.setattr(
        os,
        "scandir",
        lambda path: iter(sorted(realScandir(path), key=lambda entry: entry.name, reverse=reverseListing)),
    )

    # ACT
    _rawFrames, fitsPaths, remainingFiles = organiser._create_directory_table(
        str(rootPath), organiser.filterKeywords, limit=2
    )

    # ASSERT
    assert fitsPaths == ["a.fits", "b.fits"]
    assert remainingFiles == 1


def test_fits_detection_checks_workspace_root_and_raw_tree(tmp_path, log) -> None:
    """Detect standard lowercase FITS files in either supported location."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)

    assert organiser._fits_files_exist() is False
    raw_fits(rootPath / "root.fits")
    assert organiser._fits_files_exist() is True
    (rootPath / "root.fits").unlink()
    nestedPath = Path(organiser.rawDir) / "2024-01-01"
    nestedPath.mkdir()
    raw_fits(nestedPath / "nested.fits")
    assert organiser._fits_files_exist() is True


def test_prepare_refresh_removes_only_workspace_database_before_empty_inventory_exit(
    tmp_path, log, monkeypatch
) -> None:
    """A requested refresh clears local SQLite sidecars before reporting no data."""
    organiser = workspace_organiser(tmp_path, log=log)
    databasePaths = [
        Path(organiser.rootDbPath),
        Path(f"{organiser.rootDbPath}-shm"),
        Path(f"{organiser.rootDbPath}-wal"),
    ]
    for databasePath in databasePaths:
        databasePath.write_text("stale", encoding="utf-8")
    monkeypatch.setattr(organiser, "_select_instrument", lambda: None)
    monkeypatch.setattr(organiser, "_fits_files_exist", lambda: False)

    with pytest.raises(SystemExit):
        organiser.prepare(refresh=True)

    assert not any(databasePath.exists() for databasePath in databasePaths)


def test_instrument_selection_normalises_xshooter_and_loads_sof_map(tmp_path, log) -> None:
    """Select the XSH configuration from the instrument stored in SQLite."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (instrume TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES ('XSHOOTER')")

    organiser._select_instrument()

    assert organiser.instrument == "xsh"
    assert organiser.kw("SEQ_ARM") == "ESO SEQ ARM"
    assert organiser.sofMapLookup["bias_frame"]["recipe"] == "mbias"


def test_get_incomplete_raw_frames_set_loads_the_sof_map_lazily_like_the_reducer_path(tmp_path, log) -> None:
    """`reducer.reduce()` builds a fresh `data_organiser` and calls `get_incomplete_raw_frames_set` without
    ever calling `prepare()` or `_select_instrument()` first. Before DY-266 that silently reported every
    missing calibration as `unknown`; it must now name the real one."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (instrume TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES ('SOXS')")
    organiser.conn.execute(
        'CREATE TABLE raw_frame_sets ("eso seq arm" TEXT, "mjd-obs" REAL, "eso dpr tech" TEXT, '
        '"eso dpr type" TEXT, "slit" TEXT, "eso obs name" TEXT, "eso obs id" INTEGER, '
        "sof TEXT, recipe TEXT, binning TEXT, rospeed TEXT, gain REAL, complete INTEGER)"
    )
    organiser.conn.execute(
        'CREATE TABLE failed_products (sof TEXT, recipe TEXT, "eso seq arm" TEXT, binning TEXT, '
        "rospeed TEXT, gain REAL, error_message TEXT)"
    )
    for calibrationType in ("mbias", "mdark", "disp_solution", "order_centres", "mflat", "spat_solution", "std_flux"):
        organiser.conn.execute(f"CREATE TABLE cal_{calibrationType} (sof TEXT, upstream_status TEXT)")  # noqa: S608
    organiser.conn.execute(
        "INSERT INTO raw_frame_sets VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            "VIS",
            60000.0,
            "ECHELLE,SLIT,NODDING",
            "OBJECT",
            "SLIT1.0",
            "target",
            1,
            "NOD_A.sof",
            "nod_obj",
            "1x1",
            "100",
            1.0,
            0,
        ),
    )
    organiser.conn.execute("INSERT INTO cal_mbias VALUES ('NOD_A.sof', 'pass')")
    organiser.conn.execute("INSERT INTO cal_spat_solution VALUES ('NOD_A.sof', 'pass')")
    organiser.conn.execute("INSERT INTO cal_std_flux VALUES ('NOD_A.sof', 'pass')")

    # THE EXACT SHAPE reducer.reduce() USES: A FRESH ORGANISER, NO prepare() OR _select_instrument() CALLED FIRST
    assert not hasattr(organiser, "sofMapLookup")

    result = organiser.get_incomplete_raw_frames_set()

    assert result["missing calibrations"].tolist() == ["master flat (not observed)"]


def test_session_list_and_switch_retarget_workspace_symlinks(tmp_path, log) -> None:
    """List sessions deterministically and retarget all root assets on switch."""
    organiser = workspace_organiser(tmp_path, log=log)
    sessionsPath = Path(organiser.sessionsDir)
    for sessionName in ("base", "science"):
        sessionPath = sessionsPath / sessionName
        sessionPath.mkdir()
        for directoryName in ("reduced", "qc", "sof"):
            (sessionPath / directoryName).mkdir()
        for fileName in ("soxspipe.yaml", "soxspipe.log"):
            (sessionPath / fileName).write_text(sessionName, encoding="utf-8")
    Path(organiser.sessionIdFile).write_text("base", encoding="utf-8")
    organiser.sessionPath = str(sessionsPath / "base")
    organiser._symlink_session_assets_to_workspace_root()

    currentSession, allSessions = organiser.session_list(silent=True)
    organiser.session_switch("science")

    assert currentSession == "base"
    assert allSessions == ["base", "science"]
    assert Path(organiser.sessionIdFile).read_text(encoding="utf-8") == "science"
    for assetName in ("reduced", "qc", "sof", "soxspipe.yaml", "soxspipe.log"):
        rootAsset = Path(organiser.rootDir) / assetName
        assert rootAsset.is_symlink()
        assert Path(os.readlink(rootAsset)) == sessionsPath / "science" / assetName


def test_session_list_and_switch_preserve_missing_and_active_session_contracts(tmp_path, log, capsys) -> None:
    """Session commands report absent, unknown, and already-active sessions safely."""
    organiser = workspace_organiser(tmp_path, log=log)

    assert organiser.session_list(silent=True) == (None, None)

    sessionPath = Path(organiser.sessionsDir) / "base"
    sessionPath.mkdir()
    Path(organiser.sessionIdFile).write_text("base", encoding="utf-8")
    organiser.sessionPath = str(sessionPath)

    assert organiser.session_switch("base") is None
    assert organiser.session_switch("missing") is None

    output = capsys.readouterr().out
    assert "already in use" in output
    assert "There is no session" in output


def test_move_misc_files_keeps_workspace_metadata_and_moves_unrelated_files(tmp_path, log) -> None:
    """Workspace preparation archives unrelated root files without moving metadata."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    (rootPath / "notes.txt").write_text("move", encoding="utf-8")
    (rootPath / "README.txt").write_text("keep", encoding="utf-8")
    (rootPath / "soxspipe-helper.txt").write_text("keep", encoding="utf-8")
    (rootPath / "settings.yaml").write_text("keep", encoding="utf-8")

    organiser._move_misc_files()

    assert (Path(organiser.miscDir) / "notes.txt").read_text(encoding="utf-8") == "move"
    assert (rootPath / "README.txt").is_file()
    assert (rootPath / "soxspipe-helper.txt").is_file()
    assert (rootPath / "settings.yaml").is_file()


@pytest.mark.parametrize("failure", [True, False])
def test_session_refresh_rebuilds_the_active_session_inventory(tmp_path, log, monkeypatch, failure: bool) -> None:
    """Refreshing an active session rebuilds its SOFs for either status transition."""
    # ARRANGE
    organiser = workspace_organiser(tmp_path, log=log)
    sessionPath = Path(organiser.sessionsDir) / "base"
    sessionPath.mkdir()
    Path(organiser.sessionIdFile).write_text("base", encoding="utf-8")
    connection = sqlite3.connect(":memory:")
    calls: list[str] = []

    monkeypatch.setattr(
        organiser,
        "_get_or_create_db_connection",
        lambda: (connection, False),
    )
    monkeypatch.setattr(organiser, "_load_session_settings", lambda: calls.append("settings"))
    monkeypatch.setattr(organiser, "_select_instrument", lambda: calls.append("instrument"))
    monkeypatch.setattr(organiser, "build_sof_files", lambda **kwargs: calls.append("sofs"))

    # ACT
    reset = organiser.session_refresh(silent=True, failure=failure)

    # ASSERT
    assert reset is False
    assert organiser.sessionId == "base"
    assert organiser.sessionPath == str(sessionPath)
    assert calls == ["settings", "instrument", "sofs"]


def _sof_map_organiser(tmp_path, log):
    """Return an organiser whose base session maps `new.sof`, `incomplete.sof` and `existing.sof`."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.sessionPath = str(Path(organiser.sessionsDir) / "base")
    Path(organiser.sessionPath).mkdir()
    organiser.conn = sqlite3.connect(":memory:")
    pd.DataFrame(
        [
            {"sof": "new.sof", "filepath": "./raw/bias-1.fits", "tag": "BIAS_VIS", "complete": 1},
            {"sof": "new.sof", "filepath": "./raw/bias-2.fits", "tag": "BIAS_VIS", "complete": 1},
            {"sof": "incomplete.sof", "filepath": "./raw/dark.fits", "tag": "DARK_VIS", "complete": 0},
            {"sof": "existing.sof", "filepath": "./raw/old.fits", "tag": "BIAS_VIS", "complete": 1},
        ]
    ).to_sql("sof_map_base", organiser.conn, index=False)
    sofPath = Path(organiser.sessionPath) / "sof"
    sofPath.mkdir()
    return organiser, sofPath


def _sof_rows(path: Path) -> list[list[str]]:
    return [line.split() for line in path.read_text(encoding="utf-8").splitlines()]


def test_write_sof_files_writes_only_complete_inventories(tmp_path, log) -> None:
    """Write every complete database inventory and no incomplete one."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)

    # ACT
    organiser._write_sof_files()

    # ASSERT
    assert _sof_rows(sofPath / "new.sof") == [
        ["./raw/bias-1.fits", "BIAS_VIS"],
        ["./raw/bias-2.fits", "BIAS_VIS"],
    ]
    assert _sof_rows(sofPath / "existing.sof") == [["./raw/old.fits", "BIAS_VIS"]]
    assert not (sofPath / "incomplete.sof").exists()


def test_write_sof_files_interrupted_write_leaves_no_partial_sof(tmp_path, log, monkeypatch) -> None:
    """A write that fails part-way leaves no SOF under its final name, and the next build writes it whole."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)
    realOpen = open

    class _HalfWriter:
        def __init__(self, handle):
            self._handle = handle

        def write(self, text):
            self._handle.write(text[: len(text) // 2])
            self._handle.flush()
            raise OSError("simulated kill during the SOF write")

        def __enter__(self):
            return self

        def __exit__(self, *excInfo):
            self._handle.close()
            return False

    def _failing_open(path, mode="r", *args, **kwargs):
        handle = realOpen(path, mode, *args, **kwargs)
        # THE SOF WRITER OPENS ITS TEMPORARY FILE BY DESCRIPTOR, RELATIVE TO THE OPEN SOF FOLDER
        isSofWrite = isinstance(path, int) or Path(path).resolve().parent == sofPath.resolve()
        if isSofWrite and ("w" in mode or "x" in mode):
            return _HalfWriter(handle)
        return handle

    # THE PACKAGE EXPORTS THE CLASS UNDER THE MODULE NAME, SO PATCH THE MODULE ITSELF
    organiserModule = importlib.import_module("soxspipe.commonutils.data_organiser")
    monkeypatch.setattr(organiserModule, "open", _failing_open, raising=False)

    # ACT
    with pytest.raises(OSError, match="simulated kill"):
        organiser._write_sof_files()
    leftAfterFailure = sorted(path.name for path in sofPath.iterdir())
    monkeypatch.undo()
    organiser._write_sof_files()

    # ASSERT
    assert leftAfterFailure == []
    assert _sof_rows(sofPath / "new.sof") == [
        ["./raw/bias-1.fits", "BIAS_VIS"],
        ["./raw/bias-2.fits", "BIAS_VIS"],
    ]
    assert sorted(path.name for path in sofPath.iterdir()) == ["existing.sof", "new.sof"]


def test_write_sof_files_repairs_a_truncated_sof(tmp_path, log) -> None:
    """A SOF left truncated by an earlier killed write is rewritten from the SOF map."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)
    (sofPath / "new.sof").write_text("./raw/bias-1.fits  BIAS_VIS\n./raw/bi", encoding="utf-8")

    # ACT
    organiser._write_sof_files()

    # ASSERT
    assert _sof_rows(sofPath / "new.sof") == [
        ["./raw/bias-1.fits", "BIAS_VIS"],
        ["./raw/bias-2.fits", "BIAS_VIS"],
    ]


def test_write_sof_files_keeps_an_existing_sof_it_cannot_read(tmp_path, log, monkeypatch) -> None:
    """A SOF that exists but cannot be read is kept, with a warning, rather than replaced unseen."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)
    lockedPath = sofPath / "existing.sof"
    lockedPath.write_text("unreadable content\n", encoding="utf-8")
    realOpen = open

    def _locked_open(path, mode="r", *args, **kwargs):
        if not isinstance(path, int) and Path(path).resolve() == lockedPath.resolve() and mode == "r":
            raise PermissionError("simulated unreadable SOF")
        return realOpen(path, mode, *args, **kwargs)

    # THE PACKAGE EXPORTS THE CLASS UNDER THE MODULE NAME, SO PATCH THE MODULE ITSELF
    organiserModule = importlib.import_module("soxspipe.commonutils.data_organiser")
    monkeypatch.setattr(organiserModule, "open", _locked_open, raising=False)

    # ACT
    organiser._write_sof_files()

    # ASSERT
    assert lockedPath.read_text(encoding="utf-8") == "unreadable content\n"
    assert (sofPath / "new.sof").exists()
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("existing.sof" in message for message in warnings)


def test_write_sof_files_refuses_a_sof_folder_swapped_for_a_link_after_its_check(tmp_path, log, monkeypatch) -> None:
    """A `sof` folder swapped for a link out of the workspace after its check gets no SOF written through it."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)
    outsidePath = tmp_path / "outside"
    outsidePath.mkdir()
    organiserModule = importlib.import_module("soxspipe.commonutils.data_organiser")
    realValidate = organiserModule._validate_owned_path

    def _validate_then_swap(path, owner, label):
        checked = realValidate(path, owner, label)
        if label == "SOF directory":
            sofPath.rename(sofPath.with_name("sof-moved"))
            sofPath.symlink_to(outsidePath, target_is_directory=True)
        return checked

    monkeypatch.setattr(organiserModule, "_validate_owned_path", _validate_then_swap)

    # ACT
    with pytest.raises(_UnsafePathError):
        organiser._write_sof_files()

    # ASSERT
    assert list(outsidePath.iterdir()) == []


def test_write_sof_files_keeps_a_complete_current_sof_untouched(tmp_path, log) -> None:
    """A SOF whose content already matches the SOF map is not rewritten."""
    # ARRANGE
    organiser, sofPath = _sof_map_organiser(tmp_path, log)
    organiser._write_sof_files()
    oldTime = 1_000_000_000
    for sof in sofPath.iterdir():
        os.utime(sof, ns=(oldTime, oldTime))

    # ACT
    organiser._write_sof_files()

    # ASSERT
    assert {sof.name: sof.stat().st_mtime_ns for sof in sofPath.iterdir()} == {
        "existing.sof": oldTime,
        "new.sof": oldTime,
    }


def test_directory_sync_removes_stale_database_and_sof_rows(tmp_path, log) -> None:
    """Drop database inventory for a raw file that no longer exists on disk."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (filepath TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES ('./raw/missing.fits')")
    organiser.conn.execute("CREATE TABLE sof_map_base (sof TEXT, filepath TEXT)")
    organiser.conn.execute("INSERT INTO sof_map_base VALUES ('missing.sof', './raw/missing.fits')")

    organiser._sync_sql_table_to_directory(organiser.rawDir, "raw_frames")

    assert organiser.conn.execute("SELECT * FROM raw_frames").fetchall() == []
    assert organiser.conn.execute("SELECT * FROM sof_map_base").fetchall() == []


def test_directory_sync_removes_a_stale_absolute_database_path(tmp_path, log) -> None:
    """Remove stale legacy absolute paths from both database inventories."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    stalePath = str(Path(organiser.rawDir) / "missing.fits")
    organiser.conn.execute("CREATE TABLE raw_frames (filepath TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES (?)", (stalePath,))
    organiser.conn.execute("CREATE TABLE sof_map_base (sof TEXT, filepath TEXT)")
    organiser.conn.execute("INSERT INTO sof_map_base VALUES (?, ?)", ("missing.sof", stalePath))

    organiser._sync_sql_table_to_directory(organiser.rawDir, "raw_frames")

    assert organiser.conn.execute("SELECT * FROM raw_frames").fetchall() == []
    assert organiser.conn.execute("SELECT * FROM sof_map_base").fetchall() == []


def test_directory_sync_rejects_database_paths_outside_the_workspace(tmp_path, log) -> None:
    """Reject a database path that escapes the workspace ownership boundary."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (filepath TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES ('../../outside.fits')")

    with pytest.raises(_UnsafePathError, match="database filepath"):
        organiser._sync_sql_table_to_directory(organiser.rawDir, "raw_frames")


def test_directory_sync_rejects_an_unknown_sql_table_name(tmp_path, log) -> None:
    """Reject table names before they can be interpolated into a query."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.conn = sqlite3.connect(":memory:")

    with pytest.raises(ValueError, match="raw_frames"):
        organiser._sync_sql_table_to_directory(organiser.rawDir, "raw_frames; DROP TABLE raw_frames")


def test_raw_frame_sync_indexes_and_moves_a_new_root_frame(tmp_path, log, monkeypatch) -> None:
    """A discovered frame is indexed once and moved into its dated raw directory."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.conn = sqlite3.connect(":memory:")
    sourcePath = Path(organiser.rootDir) / "new-frame.fits"
    sourcePath.write_text("synthetic frame", encoding="utf-8")
    destinationPath = Path(organiser.rawDir) / "2024-01-02" / sourcePath.name
    frames = pd.DataFrame(
        [
            {
                "file": sourcePath.name,
                "eso dpr tech": "ECHELLE,SLIT,STARE",
                "mjd-date": "2024-01-02",
                "filepath": str(destinationPath),
            }
        ]
    )
    pd.DataFrame(columns=frames.columns).to_sql("raw_frames", organiser.conn, index=False)
    scans = iter([(frames.copy(), [str(sourcePath)], 1), (None, None, 0)])

    monkeypatch.setattr(
        organiser,
        "_create_directory_table",
        lambda **_: next(scans),
    )
    monkeypatch.setattr(
        organiser,
        "_populate_raw_frames_extra_columns",
        lambda table: table.copy(),
    )

    organiser._sync_raw_frames(skipSqlSync=True)

    assert not sourcePath.exists()
    assert destinationPath.read_text(encoding="utf-8") == "synthetic frame"
    indexed = pd.read_sql("SELECT file, filepath FROM raw_frames", organiser.conn)
    assert indexed.to_dict("records") == [{"file": "new-frame.fits", "filepath": str(destinationPath)}]


def test_sync_raw_frames_binds_a_hostile_mismatch_delete_as_a_parameter(tmp_path, log, monkeypatch) -> None:
    """A mismatched-location cleanup delete binds the filepath as a parameter.

    `_sync_raw_frames` joined the mismatched filepaths into `WHERE filepath IN
    (...)` as raw SQL text. A filepath containing a quote could close the
    string literal early and turn the delete into `OR 1=1`, removing every row
    rather than only the mismatched one.
    """
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.conn = sqlite3.connect(":memory:")
    # THE SOURCE LOCATION MUST ALREADY LOOK LIKE A DATED RAW-ARCHIVE PATH FOR
    # `_sync_raw_frames` TO TREAT A DIFFERING DESTINATION AS A STALE DATABASE
    # ROW TO DELETE, RATHER THAN A NEW FRAME TO MOVE.
    organiser.rootDir = str(tmp_path / "raw" / "2024-01-02")
    os.makedirs(organiser.rootDir)
    # THE DATED FOLDERS BELONG TO THE VALIDATED RAW DIRECTORY, WHICH THE FILING GUARD ALLOWS AS A DESTINATION
    organiser.rawDir = str(tmp_path / "raw")
    sourcePath = Path(organiser.rootDir) / "dup.fits"
    sourcePath.write_text("synthetic frame", encoding="utf-8")
    hostileDestination = str(tmp_path / "raw" / "2024-01-03" / 'evil") OR 1=1 --.fits')
    survivingPath = str(tmp_path / "raw" / "2024-01-01" / "keep.fits")

    knownFrames = pd.DataFrame(
        [
            {
                "file": "keep.fits",
                "eso dpr tech": "ECHELLE,SLIT,STARE",
                "mjd-date": "2024-01-01",
                "filepath": survivingPath,
            }
        ]
    )
    knownFrames.to_sql("raw_frames", organiser.conn, index=False)
    frames = pd.DataFrame(
        [
            {
                "file": "dup.fits",
                "eso dpr tech": "ECHELLE,SLIT,STARE",
                "mjd-date": "2024-01-02",
                "filepath": hostileDestination,
            }
        ]
    )
    scans = iter([(frames.copy(), [str(sourcePath)], 1), (None, None, 0)])

    monkeypatch.setattr(
        organiser,
        "_create_directory_table",
        lambda **_: next(scans),
    )
    monkeypatch.setattr(
        organiser,
        "_populate_raw_frames_extra_columns",
        lambda table: table.copy(),
    )

    organiser._sync_raw_frames(skipSqlSync=True)

    remaining = pd.read_sql("SELECT file FROM raw_frames", organiser.conn)
    # ONLY THE ROW MATCHING THE EXACT HOSTILE FILEPATH IS REMOVED. IF THE
    # PAYLOAD WERE STILL INTERPOLATED, THE `OR 1=1` WOULD HAVE DELETED
    # `keep.fits` TOO, LEAVING THE TABLE EMPTY.
    assert remaining["file"].tolist() == ["keep.fits"]


def test_prepare_indexes_a_raw_frame_and_creates_a_base_session(tmp_path, log, monkeypatch) -> None:
    """Prepare a disposable workspace through its public setup workflow."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    rawPath = harvestable_raw_fits(rootPath / "bias.fits")
    monkeypatch.chdir(rootPath)

    organiser.prepare(report=False)

    assert not rawPath.exists()
    indexedFrames = pd.read_sql("SELECT file, filepath FROM raw_frames", organiser.conn)
    assert indexedFrames.to_dict("records") == [{"file": "bias.fits", "filepath": "./raw/2024-01-02/bias.fits"}]
    assert (rootPath / "sessions" / "base" / "soxspipe.yaml").is_file()
    assert (rootPath / "sof").is_symlink()


def _prepared_workspace(tmp_path, log, monkeypatch):
    """Return the organiser and root path of a workspace with one raw frame, as `soxspipe prep` runs in it."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    harvestable_raw_fits(rootPath / "bias.fits")
    monkeypatch.chdir(rootPath)
    return organiser, rootPath


def test_prepare_writes_a_readme_in_the_reduced_folder_that_links_to_the_product_pages(
    tmp_path, log, monkeypatch
) -> None:
    """A fresh workspace gets one README at the top of `reduced/`, and none in the folders below it."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)

    organiser.prepare(report=False)

    readme = (rootPath / "reduced" / "README.md").read_text()
    assert "https://soxspipe.readthedocs.io/en/main/recipes/soxs_mbias.html" in readme
    assert "https://soxspipe.readthedocs.io/en/main/recipes/soxs_stare.html" in readme
    assert [path.name for path in (rootPath / "reduced").iterdir()] == ["README.md"]


def test_prepare_restores_a_readme_that_differs_from_the_packaged_text(tmp_path, log, monkeypatch) -> None:
    """A later `prep` replaces an edited or outdated README with the packaged text."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)
    readmePath = rootPath / "reduced" / "README.md"
    packagedText = readmePath.read_text()
    readmePath.write_text("my own notes\n")

    organiser.prepare(report=False)

    assert readmePath.read_text() == packagedText


def test_prepare_does_not_rewrite_a_readme_that_matches_the_packaged_text(tmp_path, log, monkeypatch) -> None:
    """A README that is already current keeps its inode and its modification time."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)
    readmePath = rootPath / "reduced" / "README.md"
    os.utime(readmePath, ns=(1_000_000_000, 1_000_000_000))
    before = readmePath.stat()

    organiser.prepare(report=False)

    after = readmePath.stat()
    assert (after.st_ino, after.st_mtime_ns) == (before.st_ino, before.st_mtime_ns)


def test_prepare_leaves_a_readme_that_is_a_symbolic_link_alone(tmp_path, log, monkeypatch) -> None:
    """A README that links elsewhere is not written through, and stays a link."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)
    readmePath = rootPath / "reduced" / "README.md"
    readmePath.unlink()
    target = tmp_path / "elsewhere.md"
    target.write_text("elsewhere\n")
    readmePath.symlink_to(target)

    organiser.prepare(report=False)

    assert readmePath.is_symlink()
    assert target.read_text() == "elsewhere\n"


def test_prepare_leaves_a_dangling_readme_symbolic_link_alone(tmp_path, log, monkeypatch) -> None:
    """A README link whose target is missing is not written through, so its target is not created."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)
    readmePath = rootPath / "reduced" / "README.md"
    readmePath.unlink()
    target = tmp_path / "missing.md"
    readmePath.symlink_to(target)

    organiser.prepare(report=False)

    assert readmePath.is_symlink()
    assert not target.exists()


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="the platform has no named pipes")
def test_prepare_does_not_open_a_readme_that_is_not_a_regular_file(tmp_path, log, monkeypatch) -> None:
    """A named pipe at the README path is skipped without a warning."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)
    readmePath = rootPath / "reduced" / "README.md"
    readmePath.unlink()
    os.mkfifo(readmePath)

    organiser.prepare(report=False)

    assert stat.S_ISFIFO(readmePath.lstat().st_mode)
    assert [message for level, message in log.messages if level == "warning" and "README" in message] == []


def test_a_dangling_reduced_link_is_skipped_without_an_error(tmp_path, log) -> None:
    """A `reduced` link whose folder is missing gets no README, and nothing is raised."""
    organiser = workspace_organiser(tmp_path, log=log)
    reducedLink = tmp_path / "reduced"
    reducedLink.symlink_to(tmp_path / "missing-folder")

    organiser._write_reduced_readme(reducedLink)

    assert not (tmp_path / "missing-folder").exists()
    assert [level for level, _ in log.messages if level == "warning"] == []


def test_a_session_made_by_session_create_keeps_its_one_readme_through_prepare(tmp_path, log, monkeypatch) -> None:
    """`session_create` writes the README, and a later `prepare` finds it current."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    organiser.prepare(report=False)

    organiser.session_create(sessionId="science", regroup=False)

    sessionReduced = rootPath / "sessions" / "science" / "reduced"
    readmePath = sessionReduced / "README.md"
    assert readmePath.is_file()
    os.utime(readmePath, ns=(1_000_000_000, 1_000_000_000))
    organiser.prepare(report=False)
    assert [path.name for path in sessionReduced.iterdir()] == ["README.md"]
    assert readmePath.stat().st_mtime_ns == 1_000_000_000


def test_a_new_session_gets_the_readme_in_its_reduced_folder(tmp_path, log) -> None:
    """The README is there from the first moment of a session, before any later `prep`."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.vlt = False
    organiser.sessionPath = str(Path(organiser.sessionsDir) / "science")
    os.makedirs(organiser.sessionPath)

    organiser._make_session_directories()

    assert (Path(organiser.sessionPath) / "reduced" / "README.md").is_file()


def test_prepare_carries_on_and_warns_when_the_readme_cannot_be_written(tmp_path, log, monkeypatch) -> None:
    """A `reduced/` folder that refuses the README (a read-only VLT folder, say) does not stop `prep`."""
    organiser, rootPath = _prepared_workspace(tmp_path, log, monkeypatch)
    copyfile = shutil.copyfile

    def refuse_the_readme(source, destination, **kwargs):
        if Path(destination).name == "README.md":
            raise PermissionError("read-only")
        return copyfile(source, destination, **kwargs)

    monkeypatch.setattr(shutil, "copyfile", refuse_the_readme)

    organiser.prepare(report=False)

    assert not (rootPath / "reduced" / "README.md").exists()
    assert (rootPath / "sessions" / "base" / "soxspipe.yaml").is_file()
    assert any("README" in message and "read-only" in message for level, message in log.messages if level == "warning")


def test_prepare_report_describes_the_completed_isolated_workspace(tmp_path, log, monkeypatch, capsys) -> None:
    """A second public preparation run reports the established workspace inventory."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    harvestable_raw_fits(rootPath / "bias.fits")
    monkeypatch.chdir(rootPath)

    organiser.prepare(report=False)
    organiser.prepare(report=True)

    output = capsys.readouterr().out
    assert f"THE `{rootPath.name}` WORKSPACE HAS BEEN PREPARED FOR DATA-REDUCTION" in output
    assert "WORKSPACE FOR HAS BEEN PREPARED" not in output
    assert "`misc/`: a lost-and-found archive" in output
    assert "`sessions/`: directory of data-reduction sessions" in output


def test_prepare_on_the_current_folder_names_the_workspace_folder_in_both_headers(
    tmp_path, log, monkeypatch, capsys
) -> None:
    """`prep .` names the folder it prepares in the opening header and in the report, never the dot."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    harvestable_raw_fits(rootPath / "bias.fits")
    monkeypatch.chdir(rootPath)
    currentFolderOrganiser = data_organiser(log=log, rootDir=".", dbConnect=False)

    currentFolderOrganiser.prepare(report=True)

    output = capsys.readouterr().out
    assert f"PREPARING THE `{rootPath.name}` WORKSPACE FOR DATA-REDUCTION\n\n" in output
    assert f"THE `{rootPath.name}` WORKSPACE HAS BEEN PREPARED FOR DATA-REDUCTION\n\n" in output
    assert "THE `.` WORKSPACE" not in output
    assert "   - `raw/`: nested folders, ordered by date, containing raw-frames." in output


def test_organiser_leaves_compressed_frames_compressed_without_an_uncompress_command(
    tmp_path, log, monkeypatch
) -> None:
    """Build the organiser over .fits.Z frames with no uncompress command on PATH."""
    layout = workspace_layout(tmp_path)
    nestedPath = layout.raw / "2024-01-01"
    nestedPath.mkdir()
    sourcePath = raw_fits(tmp_path / "source.fits")
    rootFrame = lzw_compressed_fits(sourcePath, layout.root / "root.fits.Z")
    nestedFrame = lzw_compressed_fits(sourcePath, nestedPath / "nested.fits.Z")
    emptyBin = tmp_path / "empty-bin"
    emptyBin.mkdir()
    monkeypatch.setenv("PATH", str(emptyBin))

    data_organiser(log=log, rootDir=str(layout.root), dbConnect=False)

    assert rootFrame.read_bytes() == lzw_compressed_fits(sourcePath, tmp_path / "expected.fits.Z").read_bytes()
    assert nestedFrame.exists()
    assert not (layout.root / "root.fits").exists()
    assert not (nestedPath / "nested.fits").exists()
    assert not hasattr(soxspipe.commonutils, "uncompress")


def test_fits_detection_counts_compressed_frames_at_the_root_and_in_the_raw_tree(tmp_path, log) -> None:
    """A workspace holding only .fits.Z frames still has FITS files to prepare."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    sourcePath = raw_fits(tmp_path / "source.fits")

    rootFrame = lzw_compressed_fits(sourcePath, rootPath / "root.fits.Z")
    assert organiser._fits_files_exist() is True
    rootFrame.unlink()
    nestedPath = Path(organiser.rawDir) / "2024-01-01"
    nestedPath.mkdir()
    lzw_compressed_fits(sourcePath, nestedPath / "nested.fits.Z")
    assert organiser._fits_files_exist() is True
