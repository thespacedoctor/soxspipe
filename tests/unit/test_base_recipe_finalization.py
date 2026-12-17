"""Public finalization contracts for completed recipe runs."""

from __future__ import annotations

import contextlib
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes import base_recipe
from tests.factories import product_table, qc_table

pytestmark = pytest.mark.unit

# EVERY VERDICT DELETES THE INTERRUPTED-RUN MARKER THE START OF THE RUN INSERTED (DY-2512)
CLEAR_MARKER_STATEMENTS = [
    "create table if not exists interrupted_runs (session_id text not null, sof text not null, "
    "primary key (session_id, sof))",
    "delete from interrupted_runs where session_id = ? and sof = ?",
]

# A RECIPE THAT PASSES AFTER A FAILURE RECORDS ITS RECOVERY BEFORE THE PASS, SO A KILL IN BETWEEN LOSES NOTHING
RECORD_RECOVERY_STATEMENTS = [
    "create table if not exists recovered_pending (session_id text not null, sof text not null, "
    "primary key (session_id, sof))",
    "insert or ignore into recovered_pending (session_id, sof) values (?, ?)",
]


@dataclass
class RecordingCursor:
    """Database cursor boundary that records recipe status statements."""

    statements: list[str]
    params: list[tuple[Any, ...] | None]
    wasClosed: bool = False

    def execute(self, statement: str, params: tuple[Any, ...] | None = None) -> None:
        """Record an executed database statement and its bound parameters."""
        self.statements.append(statement)
        self.params.append(params)

    def executemany(self, statement: str, rows: list[tuple[Any, ...]]) -> None:
        """Record one executed statement for each row of bound parameters."""
        for params in rows:
            self.execute(statement, params)

    def close(self) -> None:
        """Mark the cursor closed."""
        self.wasClosed = True


@dataclass
class RecordingConnection:
    """Database connection boundary that creates recording cursors."""

    statements: list[str] = field(default_factory=list)
    params: list[tuple[Any, ...] | None] = field(default_factory=list)
    cursors: list[RecordingCursor] = field(default_factory=list)
    wasClosed: bool = False

    def cursor(self) -> RecordingCursor:
        """Return a cursor that records status updates."""
        cursor = RecordingCursor(self.statements, self.params)
        self.cursors.append(cursor)
        return cursor

    def close(self) -> None:
        """Mark the connection closed."""
        self.wasClosed = True


def _recipe(*, log: Any, tmp_path: Path, qc: pd.DataFrame, status: str) -> base_recipe:
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.qc = qc
    recipe.status = status
    recipe.currentSession = "20240102"
    recipe.sofName = "synthetic"
    recipe.workspaceRootPath = str(tmp_path)
    recipe.settings = {"workspace-root-dir": str(tmp_path)}
    recipe.outDir = str(tmp_path / "tmp" / "intermediate")
    Path(recipe.outDir).mkdir(parents=True)
    return recipe


def _patch_organiser(monkeypatch: pytest.MonkeyPatch, recovered: list[object] | None = None) -> list[bool | None]:
    """Replace the data organiser with a stub and return the list of refresh requests it receives.

    The ``recoveredSofs`` of each refresh are appended to ``recovered`` when it is given.
    """
    refreshes: list[bool | None] = []

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, *, failure: bool | None = True, recoveredSofs: object = ()) -> None:
            refreshes.append(failure)
            if recovered is not None:
                recovered.append(recoveredSofs)

        def close(self) -> None:
            pass

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", RecordingOrganiser)
    return refreshes


def test_session_database_is_opened_under_a_workspace_root_that_holds_a_tilde_after_the_start(
    log: Any, tmp_path: Path
) -> None:
    """Only a leading `~` of the workspace root is expanded, so `<dir>/a~b/soxspipe.db` is the database."""
    # ARRANGE
    workspace = tmp_path / "a~b"
    workspace.mkdir()
    with contextlib.closing(sqlite3.connect(workspace / "soxspipe.db")) as setup, setup:
        setup.execute("create table product_frames (sof text, error_message text, status_20240102 text)")
        setup.execute("insert into product_frames (sof, status_20240102) values ('synthetic.sof', 'pass')")
    recipe = _recipe(log=log, tmp_path=tmp_path, qc=pd.DataFrame(), status="")
    recipe.settings = {"workspace-root-dir": str(workspace)}
    recipe.conn = None

    # ACT
    recipe._open_session_database()
    recipe.conn.close()

    # ASSERT
    assert recipe.sessionDb == f"{workspace}/soxspipe.db"
    assert recipe.status == "pass"


def test_clean_up_marks_successful_recipe_complete_and_removes_intermediates(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A passing recipe commits its session status and removes intermediates."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status="fail",
    )
    connection = RecordingConnection()
    recipe.conn = connection
    _patch_organiser(monkeypatch)

    result = recipe.clean_up()

    assert result is None
    assert connection.statements == [
        *RECORD_RECOVERY_STATEMENTS,
        "update product_frames set status_20240102 = 'pass' where sof = ?",
        *CLEAR_MARKER_STATEMENTS,
    ]
    assert connection.params == [
        None,
        ("20240102", "synthetic.sof"),
        ("synthetic.sof",),
        None,
        ("20240102", "synthetic.sof"),
    ]
    assert connection.cursors[0].wasClosed
    assert connection.wasClosed
    assert not Path(recipe.outDir).exists()
    assert not hasattr(recipe, "conn")


@pytest.mark.parametrize("previousStatus", ["fail", "running"])
def test_clean_up_refreshes_session_once_when_an_unfinished_recipe_now_passes(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    previousStatus: str,
) -> None:
    """A recipe that failed or was interrupted last time refreshes the session once its pass is stored."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status=previousStatus,
    )
    connection = RecordingConnection()
    recipe.conn = connection
    refreshes = _patch_organiser(monkeypatch)

    recipe.clean_up()

    assert connection.statements == [
        *RECORD_RECOVERY_STATEMENTS,
        "update product_frames set status_20240102 = 'pass' where sof = ?",
        *CLEAR_MARKER_STATEMENTS,
    ]
    assert refreshes == [False]


def test_clean_up_names_its_own_sof_as_recovered_when_a_failed_recipe_now_passes(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The refresh is told which SOF recovered, so the SOFs built without its products can be built again (DY-2513)."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status="fail",
    )
    recipe.conn = RecordingConnection()
    recovered: list[object] = []
    _patch_organiser(monkeypatch, recovered)

    recipe.clean_up()

    assert recovered == [["synthetic.sof"]]


def test_clean_up_names_no_recovered_sof_when_a_passing_recipe_fails(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A regression refresh recovers nothing."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["fail"], "qc_name": ["TRACE RMS"]}),
        status="pass",
    )
    recipe.conn = RecordingConnection()
    recovered: list[object] = []
    _patch_organiser(monkeypatch, recovered)

    recipe.clean_up()

    assert not any(recovered)


@pytest.mark.parametrize(
    ("qcFlag", "forceFail", "expected"),
    [
        ("pass", "N ORDERS SLIT EDGE: spill", "N ORDERS SLIT EDGE: spill"),
        ("pass", True, True),
        ("fail", False, True),
        ("pass", False, False),
    ],
    ids=["message", "bare", "flagged-qc", "no-failure"],
)
def test_clean_up_leaves_the_failure_it_was_given_on_a_recipe_with_no_database_connection(
    log: Any, tmp_path: Path, qcFlag: str, forceFail: bool | str, expected: bool | str
) -> None:
    """A `-m` recipe has no connection to record its failure in, so the reducer reads it from the recipe (DY-2642)."""
    recipe = _recipe(
        log=log, tmp_path=tmp_path, qc=pd.DataFrame({"qc_flag": [qcFlag], "qc_name": ["RON"]}), status=None
    )
    recipe.conn = None

    recipe.clean_up(forceFail=forceFail)

    assert recipe.forcedFailure == expected


@pytest.mark.parametrize("previousStatus", ["pass", None])
def test_clean_up_does_not_refresh_session_when_the_recipe_was_not_unfinished(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    previousStatus: str | None,
) -> None:
    """A recipe that passed before, or never ran, passes without paying for a SOF refresh."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status=previousStatus,
    )
    recipe.conn = RecordingConnection()
    refreshes = _patch_organiser(monkeypatch)

    recipe.clean_up()

    assert refreshes == []


def test_clean_up_does_not_refresh_session_when_a_failed_recipe_fails_again(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A recipe that failed before and fails again leaves the SOF files as they are."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["fail"], "qc_name": ["TRACE RMS"]}),
        status="fail",
    )
    recipe.conn = RecordingConnection()
    refreshes = _patch_organiser(monkeypatch)

    recipe.clean_up()

    assert refreshes == []


def test_clean_up_refreshes_session_when_failed_qc_reverses_passing_status(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A failed QC refreshes an earlier passing session as failed."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["fail"], "qc_name": ["TRACE RMS"]}),
        status="pass",
    )
    connection = RecordingConnection()
    recipe.conn = connection
    organiserCalls: list[tuple[str, object]] = []

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            organiserCalls.append(("init", kwargs))

        def session_refresh(self, *, failure: bool, recoveredSofs: object = ()) -> None:
            organiserCalls.append(("session_refresh", failure))

        def close(self) -> None:
            organiserCalls.append(("close", None))

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", RecordingOrganiser)

    recipe.clean_up()

    assert connection.statements == CLEAR_MARKER_STATEMENTS
    assert connection.wasClosed
    assert organiserCalls == [
        ("init", {"log": log, "rootDir": str(tmp_path)}),
        ("session_refresh", True),
        ("close", None),
    ]
    assert (
        "warning",
        "\nRecipe marked as failed in the database as the following QC values are outside of the acceptable limits: "
        "TRACE RMS.",
    ) in log.messages
    assert not Path(recipe.outDir).exists()


def test_clean_up_records_an_explicit_failure_reason(log: Any, tmp_path: Path) -> None:
    """An explicit recipe failure reason is stored before intermediates are removed."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status="pass",
    )
    connection = RecordingConnection()
    recipe.conn = connection

    recipe.clean_up(forceFail="synthetic calibration mismatch")

    assert connection.statements == [
        *CLEAR_MARKER_STATEMENTS,
        "update product_frames set error_message = ? where sof = ?",
    ]
    assert connection.params == [
        None,
        ("20240102", "synthetic.sof"),
        ("synthetic calibration mismatch", "synthetic.sof"),
    ]
    assert connection.wasClosed
    assert not Path(recipe.outDir).exists()
    assert (
        "error",
        "\nRecipe marked as failed in the database. synthetic calibration mismatch",
    ) in log.messages


def test_clean_up_keeps_an_explicit_failure_reason_when_a_qc_also_fails(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A failed QC marks the recipe failed without replacing the failure message."""
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["fail"], "qc_name": ["TRACE RMS"]}),
        status="pass",
    )
    connection = RecordingConnection()
    recipe.conn = connection
    refreshes: list[bool] = []

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, *, failure: bool, recoveredSofs: object = ()) -> None:
            refreshes.append(failure)

        def close(self) -> None:
            pass

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", RecordingOrganiser)

    recipe.clean_up(forceFail="synthetic calibration mismatch")

    assert connection.statements == [
        *CLEAR_MARKER_STATEMENTS,
        "update product_frames set error_message = ? where sof = ?",
    ]
    assert connection.params == [
        None,
        ("20240102", "synthetic.sof"),
        ("synthetic calibration mismatch", "synthetic.sof"),
    ]
    assert refreshes == [True]


def test_constructor_initializes_a_sof_recipe_in_an_isolated_workspace(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Initialize the public base-recipe state without touching a user session database."""
    import soxspipe.commonutils as commonutils
    import soxspipe.commonutils.toolkit as toolkit

    productPath = tmp_path / "reduced" / "synthetic.fits"
    organiserCalls: list[dict[str, object]] = []

    class IsolatedOrganiser:
        """Session lookup boundary with no external workspace state."""

        def __init__(self, **kwargs: object) -> None:
            organiserCalls.append(kwargs)

        def session_list(self, *, silent: bool) -> tuple[bool, list[str]]:
            assert silent is True
            return False, []

        def close(self) -> None:
            return None

    monkeypatch.setattr(commonutils, "data_organiser", IsolatedOrganiser)
    monkeypatch.setattr(
        toolkit,
        "predict_product_path",
        lambda *_, **__: (str(productPath), "2024-01-02"),
    )
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda receivedLog, _: receivedLog)
    monkeypatch.setattr(toolkit, "get_calibrations_path", lambda **_: "calibrations")
    monkeypatch.setattr(
        toolkit,
        "utility_setup",
        lambda **_: (str(tmp_path / "qc"), str(tmp_path / "products")),
    )

    recipe = base_recipe(
        log=log,
        settings={"workspace-root-dir": str(tmp_path), "instrument": "soxs"},
        inputFrames=str(tmp_path / "synthetic.sof"),
        recipeName="soxs-mbias",
        command="soxspipe mbias synthetic.sof",
        turnOffMP=True,
    )

    assert recipe.sofName == "synthetic"
    assert recipe.productPath == str(productPath)
    assert recipe.startNightDate == "2024-01-02"
    assert recipe.calibrationRootPath == "calibrations"
    assert recipe.conn is None
    assert recipe.qc.empty
    assert recipe.products.empty
    assert recipe.kw("INSTRUME") == "INSTRUME"
    assert organiserCalls == [{"log": log, "rootDir": str(tmp_path), "dbConnect": False}]


def test_input_frame_validation_records_consistent_vis_detector_metadata(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Accept a uniform VIS inventory and derive its detector measurement units."""
    import importlib

    from astropy.table import Table

    recipeModule = importlib.import_module("soxspipe.recipes.base_recipe")
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.kw = lambda name: name
    recipe.settings = {"instrument": "soxs"}
    recipe.recipeName = "soxs-stare"
    recipe.get_recipe_settings = lambda: {"frame-clipping-sigma": 3.0}
    summary = Table(
        {
            "SEQ_ARM": ["VIS"],
            "INSTRUME": ["SOXS"],
            # A RAW FRAME CARRIES NO PRO_CATG; ONLY RAW FRAMES ARE READ FOR READ NOISE (DY-1457)
            "PRO_CATG": [None],
            "CDELT1": [1],
            "CDELT2": [1],
            "DET_READ_SPEED": ["fast"],
            "CONAD": [1.1],
            "GAIN": [1.0],
            "DPR_TYPE": ["OBJECT"],
            "SLIT_VIS": ["SLIT1.0"],
            "RON": [3.5],
            "PRO_TYPE": [None],
            "DPR_TECH": ["ECHELLE,SLIT"],
            "PRO_TECH": [None],
            "DPR_CATG": ["SCIENCE"],
        }
    )

    class UniformFrames:
        """One-frame inventory exposing the ImageFileCollection query seam."""

        def __init__(self) -> None:
            self.summary = summary

        def files_filtered(self, *, include_path: bool, **filters: object) -> list[str]:
            assert include_path is True
            # THIS SCENE NAMES NO MASTER BIAS, SO ANY PRO_CATG FILTER FINDS NOTHING
            return [] if filters else ["science.fits"]

        def values(self, keyword: str, *, unique: bool) -> list[object]:
            assert unique is True
            return list(summary[keyword])

    class DetectorLookup:
        """Deterministic detector settings source for validation behavior."""

        def __init__(self, **_: object) -> None:
            return None

        def get(self, arm: str) -> dict[str, object]:
            assert arm == "VIS"
            return {"dispersion-axis": "x", "gain": 2.0, "ron": 4.0}

    recipe.inputFrames = UniformFrames()
    monkeypatch.setattr(recipeModule, "detector_lookup", DetectorLookup)

    imageTypes, imageTechnology, imageCategories = recipe._verify_input_frames_basics()

    assert recipe.arm == "VIS"
    assert recipe.inst == "soxs"
    assert recipe.axisA == "x"
    assert recipe.axisB == "y"
    assert recipe.detectorParams["binning"] == [1, 1]
    assert recipe.detectorParams["gain"].value == pytest.approx(1.1)
    assert recipe.detectorParams["ron"].value == pytest.approx(3.5)
    assert set(imageTypes) == {"OBJECT"}
    assert set(imageTechnology) == {"ECHELLE,SLIT"}
    assert set(imageCategories) == {"SCIENCE"}


def test_report_output_prints_a_count_with_no_decimals_and_a_whole_number_measure_with_four(
    log: Any,
) -> None:
    """A count prints as an integer even beside a float that equals a whole number; the float keeps four decimals."""
    # ARRANGE
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.verbose = False
    recipe.conn = None
    recipe.sofName = "synthetic"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.recipeName = "soxs-mbias"
    recipe.inst = "xsh"
    recipe.recipeSettings = {}
    recipe.qc = qc_table().assign(qc_value=2.0)
    recipe.products = product_table()
    recipe.add_qc(
        qcName="N ORDERS",
        qcValue=5,
        qcComment="Number of orders",
        reductionDateUtc="2024-01-02T04:05:06",
        qcUnit="",
        toHeader=True,
        qcOrder=None,
    )

    # ACT
    recipe.report_output()

    # ASSERT
    printed = "\n".join(message for level, message in log.messages if level == "print")
    rows = [[cell.strip() for cell in line.strip("| ").split("|")] for line in printed.splitlines() if "|" in line]
    values = {row[0]: row[1] for row in rows}
    assert values["N ORDERS"] == "5"
    assert values["RON"] == "2.0000"


def test_report_output_deduplicates_qc_and_hides_paths_in_console_mode(
    log: Any,
) -> None:
    """Console reporting retains the last QC value and does not expose file paths."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.verbose = False
    recipe.conn = None
    recipe.sofName = "synthetic"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.recipeName = "soxs-mbias"
    recipe.inst = "xsh"
    recipe.recipeSettings = {}
    recipe.qc = pd.concat(
        [
            qc_table(),
            qc_table().assign(qc_value=4.1, reduction_date_utc="2024-01-02T05:06:07"),
        ],
        ignore_index=True,
    )
    recipe.products = product_table()

    reported = recipe.report_output()

    assert reported["qc_value"].tolist() == [4.1]
    assert reported["sof_name"].tolist() == ["synthetic.sof"]
    assert "file_path" not in recipe.products.columns
    assert any("SOXS-MBIAS QC METRICS" in message for level, message in log.messages)


def test_report_output_keeps_every_per_order_qc_row_but_lists_only_the_all_order_row_on_the_console(
    log: Any,
) -> None:
    """Per-order QCs carry their own names, so none is deduplicated away, and only the all-order row is printed."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.verbose = False
    recipe.conn = None
    recipe.sofName = "synthetic"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.recipeName = "soxs-stare"
    recipe.inst = "xsh"
    recipe.recipeSettings = {"qc-acceptable-ranges": {"snr-median": [0.0, 5.0]}}
    base = qc_table().iloc[0:0]
    rows = [("SNR MEDIAN", None, 10.0), ("SNR MEDIAN O1", 1, 20.0), ("SNR MEDIAN O2", 2, 30.0)]
    recipe.qc = pd.concat(
        [base, *[qc_table().assign(qc_name=name, qc_order=order, qc_value=value) for name, order, value in rows]],
        ignore_index=True,
    )
    recipe.qc["qc_order"] = recipe.qc["qc_order"].astype(object)
    recipe.products = product_table()

    reported = recipe.report_output()

    assert sorted(reported["qc_name"]) == ["SNR MEDIAN", "SNR MEDIAN O1", "SNR MEDIAN O2"]
    flags = reported.set_index("qc_name")["qc_flag"].to_dict()
    assert flags == {"SNR MEDIAN": "fail", "SNR MEDIAN O1": "pass", "SNR MEDIAN O2": "pass"}
    printed = " ".join(message for level, message in log.messages)
    assert printed.count("SNR MEDIAN") == 1


def test_a_sof_stored_as_failed_is_refreshed_once_by_the_real_open_then_clean_up_sequence(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A row stored as `fail` is read as the previous status by the real start write, then refreshes once."""
    # ARRANGE
    databasePath = tmp_path / "soxspipe.db"
    with contextlib.closing(sqlite3.connect(databasePath)) as setup, setup:
        setup.execute("create table product_frames (sof text, error_message text, status_20240102 text)")
        setup.execute("insert into product_frames (sof, status_20240102) values ('synthetic.sof', 'fail')")
    recipe = _recipe(
        log=log,
        tmp_path=tmp_path,
        qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}),
        status="",
    )
    recipe.settings = {"workspace-root-dir": str(tmp_path)}
    recipe.conn = None
    refreshes = _patch_organiser(monkeypatch)

    # ACT
    recipe._open_session_database()
    previousStatus = recipe.status
    recipe.clean_up()

    # ASSERT
    assert previousStatus == "fail"
    assert refreshes == [False]
    with contextlib.closing(sqlite3.connect(databasePath)) as verify:
        storedStatus = verify.execute("select status_20240102 from product_frames").fetchone()[0]
    assert storedStatus == "pass"


def test_clean_up_passes_the_sof_but_not_a_product_the_recipe_did_not_write(log: Any, tmp_path: Path) -> None:
    """The missing file is stored as `unwritten`, which is neither a pass nor a failure of the SOF (DY-2778)."""
    # ARRANGE
    databasePath = tmp_path / "soxspipe.db"
    with contextlib.closing(sqlite3.connect(databasePath)) as setup, setup:
        setup.execute("create table product_frames (sof text, file text, status_20240102 text)")
        setup.executemany(
            "insert into product_frames values (?, ?, 'fail')",
            [
                ("synthetic.sof", "synthetic_SPECTRUM.fits"),
                ("synthetic.sof", "synthetic_2D.fits"),
                ("other.sof", "synthetic_2D.fits"),
            ],
        )
    recipe = _recipe(
        log=log, tmp_path=tmp_path, qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}), status=None
    )
    recipe.unwrittenProducts = ("synthetic_2D.fits",)
    recipe.conn = sqlite3.connect(databasePath, isolation_level=None)

    # ACT
    recipe.clean_up()

    # ASSERT
    with contextlib.closing(sqlite3.connect(databasePath)) as connection:
        rows = connection.execute("select sof, file, status_20240102 from product_frames").fetchall()
    assert rows == [
        ("synthetic.sof", "synthetic_SPECTRUM.fits", "pass"),
        ("synthetic.sof", "synthetic_2D.fits", "unwritten"),
        ("other.sof", "synthetic_2D.fits", "fail"),
    ]


def test_a_sof_whose_first_row_is_an_unwritten_file_opens_as_passed(log: Any, tmp_path: Path) -> None:
    """The stored status is read from one row, and a SOF with an unwritten file has passed (DY-2778)."""
    # ARRANGE
    databasePath = tmp_path / "soxspipe.db"
    with contextlib.closing(sqlite3.connect(databasePath)) as setup, setup:
        setup.execute("create table product_frames (sof text, file text, status_20240102 text)")
        setup.executemany(
            "insert into product_frames values ('synthetic.sof', ?, ?)",
            [("synthetic_2D.fits", "unwritten"), ("synthetic_SPECTRUM.fits", "pass")],
        )
    recipe = _recipe(
        log=log, tmp_path=tmp_path, qc=pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]}), status=None
    )
    recipe.settings = {**recipe.settings, "workspace-root-dir": str(tmp_path)}

    # ACT
    recipe._open_session_database()

    # ASSERT
    assert recipe.status == "pass"
    recipe.conn.close()
