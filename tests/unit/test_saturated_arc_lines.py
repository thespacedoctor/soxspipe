"""Unit tests for dropping saturated NIR arc lines before the final line detection (DY-2722)."""

from __future__ import annotations

import contextlib
import copy
import sqlite3
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.create_dispersion_map import create_dispersion_map
from soxspipe.commonutils.saturated_arc_lines import (
    SATURATED_LINES_QC,
    SATURATED_PINHOLES_COLUMN,
    AllArcLinesSaturatedError,
    drop_saturated_lines,
    flag_saturated_lines,
    sets_below_pinhole_minimum,
)
from soxspipe.commonutils.saturation import (
    checks_saturated_arcs,
    keeps_saturated_mask,
    saturated_frame,
    saturated_pixel_mask,
)
from soxspipe.recipes.base_recipe import base_recipe
from tests.factories import product_table, qc_table

pytestmark = pytest.mark.unit

NIR_LEVEL = 45000.0


def _line_image(peak: float, *, hasHole: bool = False) -> np.ndarray:
    """A 40x40 raw frame (ADU) with one Gaussian arc line centred on column 12, row 20."""
    rows, cols = np.mgrid[0:40, 0:40]
    image = 100.0 + peak * np.exp(-((cols - 12) ** 2 + (rows - 20) ** 2) / (2 * 1.5**2))
    if hasHole:
        image[20, 12] = 5.0
    return image


def _mask_with(*pixels: tuple[int, int]) -> np.ndarray:
    """A 40x40 saturated-pixel mask, True at the given (row, column) pixels."""
    mask = np.zeros((40, 40), dtype=bool)
    for row, col in pixels:
        mask[row, col] = True
    return mask


@pytest.mark.parametrize(
    ("peak", "hasHole", "isDropped"),
    [(60000.0, False, True), (60000.0, True, True), (30000.0, False, False)],
    ids=["saturated core", "saturated core with a hole", "unsaturated core"],
)
def test_a_line_is_dropped_only_when_its_core_is_saturated(peak: float, hasHole: bool, isDropped: bool) -> None:
    # ARRANGE
    mask = saturated_pixel_mask(_line_image(peak, hasHole=hasHole), NIR_LEVEL, findHoles=True)
    lines = pd.DataFrame(
        {"wavelength": [1000.0], "order": [17], "detector_x_shifted": [12.2], "detector_y_shifted": [19.8]}
    )

    # ACT
    kept, droppedCount = drop_saturated_lines(lines, mask)

    # ASSERT
    assert droppedCount == int(isDropped)
    assert len(kept.index) == int(not isDropped)


def test_a_hole_alone_within_reach_drops_the_line() -> None:
    # ARRANGE: THE SATURATED RING IS 3 OR MORE PIXELS FROM THE PREDICTED POSITION, THE HOLES ARE INSIDE IT
    image = np.full((40, 40), 100.0)
    image[16:25, 8:17] = 47000.0
    image[17:24, 9:16] = 10.0
    image[17, 9] = 47000.0
    mask = saturated_pixel_mask(image, NIR_LEVEL, findHoles=True)
    assert not (image >= NIR_LEVEL)[18:23, 10:15].any()

    # ACT AND ASSERT
    assert mask[18:23, 10:15].any()
    assert flag_saturated_lines(mask, [12.0], [20.0]).tolist() == [True]


@pytest.mark.parametrize(
    ("pixel", "expected"),
    [((22, 12), True), ((20, 14), True), ((18, 10), True), ((23, 12), False), ((20, 15), False), ((20, 9), False)],
)
def test_the_test_box_reaches_two_pixels_each_way(pixel: tuple[int, int], expected: bool) -> None:
    assert flag_saturated_lines(_mask_with(pixel), [12.0], [20.0]).tolist() == [expected]


def test_positions_off_the_frame_or_missing_are_not_saturated() -> None:
    # ARRANGE: SATURATED CORNERS, WHICH A NEGATIVE INDEX WOULD WRAP ROUND TO
    mask = _mask_with((0, 0), (39, 39), (0, 39), (39, 0))

    # ACT
    flags = flag_saturated_lines(mask, [-5.0, 60.0, np.nan, 0.0], [-5.0, 60.0, 20.0, 0.0])

    # ASSERT
    assert flags.tolist() == [False, False, False, True]


def test_the_rows_left_of_a_set_carry_the_number_of_its_saturated_pinholes() -> None:
    # ARRANGE
    lines = pd.DataFrame(
        {
            "wavelength": [1000.0, 1000.0, 1000.0, 1100.0],
            "order": [17, 17, 17, 17],
            "detector_x_shifted": [5.0, 12.0, 20.0, 30.0],
            "detector_y_shifted": [20.0, 20.0, 20.0, 20.0],
        }
    )
    original = lines.copy()

    # ACT
    kept, droppedCount = drop_saturated_lines(lines, _mask_with((20, 12)))

    # ASSERT
    assert droppedCount == 1
    assert kept["detector_x_shifted"].tolist() == [5.0, 20.0, 30.0]
    assert kept.index.tolist() == [0, 1, 2]
    assert kept[SATURATED_PINHOLES_COLUMN].tolist() == [1, 1, 0]
    pd.testing.assert_frame_equal(lines, original)


def test_saturated_pinholes_count_as_lost_when_a_set_is_judged() -> None:
    # ARRANGE: 9 PINHOLES PER SET. A LOSES 2 (SATURATED), B 3 (SATURATED), C 1 + 2 (SATURATED + UNDETECTED),
    # D 3 (UNDETECTED), E NONE
    rows = []
    for wavelength, saturated, undetected in [(1.0, 2, 0), (2.0, 3, 0), (3.0, 1, 2), (4.0, 0, 3), (5.0, 0, 0)]:
        for index in range(9 - saturated):
            rows.append(
                {
                    "wavelength": wavelength,
                    "order": 17,
                    "observed_x": np.nan if index < undetected else 10.0,
                    SATURATED_PINHOLES_COLUMN: saturated,
                }
            )
    lines = pd.DataFrame(rows)

    # ACT
    sets = sets_below_pinhole_minimum(lines, pinholeCount=9, minimumCount=7)

    # ASSERT
    assert sets["wavelength"].tolist() == [2.0, 3.0, 4.0]


def test_only_undetected_pinholes_count_when_no_saturation_was_looked_for() -> None:
    # ARRANGE
    lines = pd.DataFrame(
        {"wavelength": [1.0] * 9 + [2.0] * 9, "order": 17, "observed_x": [np.nan] * 3 + [5.0] * 6 + [5.0] * 9}
    )

    # ACT AND ASSERT
    assert sets_below_pinhole_minimum(lines, pinholeCount=9, minimumCount=7)["wavelength"].tolist() == [1.0]


@pytest.mark.parametrize("recipeName", ["soxs-disp-solution", "soxs-spat-solution"])
@pytest.mark.parametrize(
    ("instrument", "arm", "expected"),
    [("soxs", "NIR", True), ("soxs", "VIS", False), ("xsh", "NIR", False), ("xsh", "VIS", False)],
)
def test_only_soxs_nir_arcs_are_checked(recipeName: str, instrument: str, arm: str, expected: bool) -> None:
    assert checks_saturated_arcs(recipeName, instrument, arm) is expected
    assert keeps_saturated_mask(recipeName, instrument, arm) is expected


def test_a_recipe_that_is_not_an_arc_recipe_is_not_checked_as_one() -> None:
    assert checks_saturated_arcs("soxs-mflat", "soxs", "NIR") is False


def _mapper(log: Any, mask: np.ndarray | None) -> Any:
    """A bare dispersion mapper with a saturated-pixel mask."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.saturatedMask = mask
    mapper.recipeName = "soxs-disp-solution"
    mapper.dateObs = "2026-01-08T10:11:23"
    mapper.qc = pd.DataFrame()
    return mapper


def test_the_mapper_drops_no_line_and_writes_no_qc_without_a_mask(log: Any) -> None:
    # ARRANGE
    mapper = _mapper(log, None)
    lines = pd.DataFrame({"wavelength": [1.0], "order": [17], "detector_x_shifted": [5.0], "detector_y_shifted": [5.0]})

    # ACT
    result = mapper._drop_saturated_arc_lines(lines)
    mapper._write_saturated_lines_qc("2026-01-09T00:00:00")

    # ASSERT
    assert result is lines
    assert mapper.saturatedLineCount is None
    assert mapper.qc.empty


@pytest.mark.parametrize(("pixels", "count"), [([(20, 12)], 1), ([], 0)], ids=["one saturated", "none saturated"])
def test_the_mapper_records_the_number_of_dropped_lines(log: Any, pixels: list[tuple[int, int]], count: int) -> None:
    # ARRANGE
    mapper = _mapper(log, _mask_with(*pixels))
    lines = pd.DataFrame(
        {
            "wavelength": [1.0, 2.0],
            "order": [17, 17],
            "detector_x_shifted": [12.0, 30.0],
            "detector_y_shifted": [20.0, 20.0],
        }
    )

    # ACT
    result = mapper._drop_saturated_arc_lines(lines)
    mapper._write_saturated_lines_qc("2026-01-09T00:00:00")

    # ASSERT
    assert len(result.index) == 2 - count
    (row,) = mapper.qc.to_dict("records")
    assert (row["qc_name"], row["qc_value"], row["qc_unit"]) == (SATURATED_LINES_QC, count, "lines")
    assert row["to_header"] is True


def _all_saturated_error(log: Any) -> AllArcLinesSaturatedError:
    """The error the mapper raises for an arc whose only line is saturated."""
    mapper = _mapper(log, np.ones((40, 40), dtype=bool))
    lines = pd.DataFrame({"wavelength": [1.0], "order": [17], "detector_x_shifted": [5.0], "detector_y_shifted": [5.0]})
    with pytest.raises(AllArcLinesSaturatedError) as raised:
        mapper._drop_saturated_arc_lines(lines)
    return raised.value


def test_the_mapper_records_the_count_before_it_stops_when_every_line_is_saturated(log: Any) -> None:
    # ACT
    error = _all_saturated_error(log)

    # ASSERT
    assert isinstance(error, ArithmeticError)
    assert "No usable arc lines are left to fit: all 1 arc lines are saturated" in str(error)
    (row,) = error.qc.to_dict("records")
    assert (row["qc_name"], row["qc_value"]) == (SATURATED_LINES_QC, 1)


def _workflow_mapper(log: Any, lines: pd.DataFrame, mask: np.ndarray | None, seen: dict[str, Any]) -> Any:
    """A mapper whose `get` runs the real detection loop and QC writers on stubbed measurements."""
    mapper = _mapper(log, mask)
    mapper.lineDetectionTable = False
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = False
    mapper.orderTable = False
    mapper.create2DMap = False
    mapper.products = pd.DataFrame()
    mapper.arm = "NIR"
    mapper.inst = "soxs"
    mapper.debug = False
    seen["lines per pass"] = []

    def detect(*, orderPixelTable: pd.DataFrame, **kwargs: Any) -> pd.DataFrame:
        seen["lines per pass"].append(len(orderPixelTable.index))
        return orderPixelTable.assign(
            observed_x=orderPixelTable["detector_x"] - 4.0, observed_y=orderPixelTable["detector_y"]
        )

    def shift(table: pd.DataFrame, mask: pd.Series) -> tuple[pd.DataFrame, float, float]:
        # THE FIRST PASS FINDS THAT THE WHOLE LINE LIST IS 4 PX OFF
        return table.assign(detector_x_shifted=table["detector_x"] - 4.0), 4.0, 0.0

    def fit(*, orderPixelTable: pd.DataFrame, **kwargs: Any) -> tuple[Any, Any, pd.DataFrame, pd.DataFrame]:
        return np.array([1.0]), np.array([1.0]), orderPixelTable, orderPixelTable.iloc[0:0]

    mapper._initialize_recipe_settings = lambda: (False, False, 1, 1, 0)
    mapper.get_predicted_line_list = lambda: lines.copy()
    mapper._prepare_pinhole_frame = lambda: None
    mapper._generate_quicklook_and_debug_plots = lambda *args: None
    mapper._get_detection_parameters = lambda iteration, tight: (3, 5, False, False, False)
    mapper.detect_pinhole_arc_lines = detect
    mapper._explode_multiple_detections = lambda table: table
    mapper._sort_line_table_on_a_total_key = lambda table: table
    mapper._find_and_apply_cluster_shift = shift
    mapper._calculate_order_shift_statistics = lambda table, mask: (4.0, 0.0, 0.1, 0.1, 4.0, 0.1)
    mapper._clip_on_measured_line_metrics = lambda table: table
    mapper.fit_polynomials = fit
    mapper._get_output_filenames = lambda: ("good.fits", "missing.fits")
    mapper._write_line_list_qc = lambda *args: None
    mapper._prepare_line_list_columns = lambda good, clipped: (good, good)
    mapper._write_fitted_lines_file = lambda *args: None
    mapper._write_missing_lines_file = lambda *args: None
    mapper.write_map_to_file = lambda *args: "map.fits"
    mapper._create_dispersion_map_qc_plot = lambda **kwargs: []
    return mapper


def _four_lines() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "wavelength": [1.0, 2.0, 3.0, 4.0],
            "order": [17] * 4,
            "slit_index": [4] * 4,
            "slit_position": [0.0] * 4,
            "detector_x": [10.0, 16.0, 24.0, 30.0],
            "detector_y": [20.0] * 4,
        }
    )


def test_get_tests_the_shifted_positions_before_the_final_detection_pass(log: Any) -> None:
    # ARRANGE: THE LINE LIST IS 4 PX OFF. COLUMN 12 IS THE CORE OF THE SECOND LINE (16 - 4), AND COLUMN 30 IS WHERE THE
    # UNCORRECTED FOURTH LINE WOULD BE, BUT NO LINE IS THERE
    seen: dict[str, Any] = {}
    mapper = _workflow_mapper(log, _four_lines(), _mask_with((20, 12), (20, 30)), seen)

    # ACT
    *_, qc, _, detections = mapper.get()

    # ASSERT
    assert seen["lines per pass"] == [4, 4, 3]
    assert detections["wavelength"].tolist() == [1.0, 3.0, 4.0]
    values = dict(zip(qc["qc_name"], qc["qc_value"], strict=True))
    assert values[SATURATED_LINES_QC] == 1
    assert (values["DETLINES TOT"], values["DETLINES NUM"]) == (4, 3)
    # THE FRACTIONS ARE OF THE FULL LINE LIST, SATURATED LINES INCLUDED
    assert (values["DETLINES FRAC"], values["GOODLINES FRAC"]) == (0.75, 0.75)


def test_get_is_unchanged_without_a_saturated_mask(log: Any) -> None:
    # ARRANGE
    seen: dict[str, Any] = {}
    mapper = _workflow_mapper(log, _four_lines(), None, seen)

    # ACT
    *_, qc, _, detections = mapper.get()

    # ASSERT
    assert seen["lines per pass"] == [4, 4, 4]
    assert SATURATED_LINES_QC not in qc["qc_name"].tolist()
    assert SATURATED_PINHOLES_COLUMN not in detections.columns


def test_get_takes_the_total_and_the_saturated_count_from_the_bootstrapped_line_list(log: Any) -> None:
    # ARRANGE: THE FIRST LIST HAS 4 LINES (2 SATURATED), THE BOOTSTRAPPED ONE 6 (1 SATURATED: COLUMN 12 = 16 - 4)
    first = _four_lines().assign(detector_x=[10.0, 16.0, 16.5, 30.0])
    bootstrapped = pd.concat([_four_lines(), _four_lines().iloc[:2].assign(detector_y=32.0)], ignore_index=True)
    mapper = _workflow_mapper(log, first, _mask_with((20, 12)), {})
    mapper._initialize_recipe_settings = lambda: (True, False, 1, 1, 0)
    mapper.create_new_static_line_list = lambda *, dispersionMapPath: bootstrapped.copy()

    # ACT
    *_, qc, _, _ = mapper.get()

    # ASSERT
    values = dict(zip(qc["qc_name"], qc["qc_value"], strict=True))
    assert (values["DETLINES TOT"], values["DETLINES NUM"], values[SATURATED_LINES_QC]) == (6, 5, 1)
    assert (values["DETLINES FRAC"], values["GOODLINES FRAC"]) == (0.833333, 0.833333)


def test_get_writes_no_saturated_qc_when_the_detections_are_supplied(log: Any) -> None:
    # ARRANGE: A TUNING RUN, WHICH REUSES THE DETECTIONS OF AN EARLIER RUN, SO NO SATURATION TEST RUNS
    mapper = _workflow_mapper(log, _four_lines(), _mask_with((20, 12)), {})
    mapper.lineDetectionTable = _four_lines().assign(observed_x=10.0, observed_y=20.0)

    # ACT
    *_, qc, _, _ = mapper.get()

    # ASSERT
    values = dict(zip(qc["qc_name"], qc["qc_value"], strict=True))
    assert SATURATED_LINES_QC not in values
    assert (values["DETLINES TOT"], values["DETLINES FRAC"]) == (4, 1.0)


def test_only_the_returned_detections_keep_the_saturated_pinhole_counts(log: Any) -> None:
    # ARRANGE: THE COUNTS SERVE A LATER TUNING RUN. THE FIT, THE QC PLOT AND THE LINE FILES DO NOT USE THEM
    mapper = _workflow_mapper(log, _four_lines(), _mask_with((20, 12)), {})
    columns: dict[str, list[str]] = {}
    fit = mapper.fit_polynomials

    def recording_fit(**kwargs: Any) -> Any:
        columns["fitted"] = list(kwargs["orderPixelTable"].columns)
        columns["missing"] = list(kwargs["missingLines"].columns)
        return fit(**kwargs)

    mapper.fit_polynomials = recording_fit

    # ACT
    *_, detections = mapper.get()

    # ASSERT
    assert SATURATED_PINHOLES_COLUMN in detections.columns
    assert SATURATED_PINHOLES_COLUMN not in columns["fitted"] + columns["missing"]


@pytest.mark.parametrize(
    ("moduleName", "frameAttribute", "methodName", "arguments"),
    [
        ("soxs_disp_solution", "pinholeFrame", "_fit_dispersion_solution", (lambda name: name,)),
        ("soxs_spatial_solution", "multiPinholeFrame", "_fit_spatial_solution", ("d", "o")),
    ],
)
def test_the_saturated_line_count_reaches_the_database_when_the_arc_fails(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    moduleName: str,
    frameAttribute: str,
    methodName: str,
    arguments: tuple[Any, ...],
) -> None:
    # ARRANGE: THE DATABASE HOLDS A ROW FROM AN EARLIER RUN OF THE SAME SOF
    error = _all_saturated_error(log)

    def failing_get() -> None:
        raise error

    module = import_module(f"soxspipe.recipes.{moduleName}")
    build_mapper = lambda **kwargs: SimpleNamespace(get=failing_get)  # noqa: E731
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "create_dispersion_map", build_mapper)
    monkeypatch.setattr(module, "create_dispersion_map", build_mapper, raising=False)
    recipeClass = getattr(module, moduleName)
    recipe = recipeClass.__new__(recipeClass)
    recipe.log = log
    recipe.kw = lambda name: name
    recipe.inst = "soxs"
    recipe.detectorTemp = 40.0
    recipe.cptemp = 10.0
    recipe.settings = {}
    recipe.recipeSettings = {}
    recipe.recipeName = "soxs-disp-solution"
    recipe.polyOrders = False
    recipe.qc = qc_table().iloc[0:0]
    recipe.products = product_table().iloc[0:0]
    recipe.sofName = "SYNTHETIC"
    recipe.startNightDate = "2026-01-07"
    recipe.dateObs = "2026-01-08T10:11:23"
    recipe.create2DMap = False
    recipe.slit_arc = None
    recipe.debug = False
    recipe.turnOffMP = True
    recipe.verbose = True
    recipe.cosmicRayProduct = None
    recipe.saturatedFrames = ()
    setattr(recipe, frameAttribute, SimpleNamespace(header={"MJDOBS": 1.0, "DATE_OBS": "2026-01-08T10:11:23"}))

    with contextlib.closing(sqlite3.connect(tmp_path / "soxspipe.db")) as conn:
        oldRow = qc_table().assign(qc_order="-1", qc_flag="pass", sof_name="SYNTHETIC.sof").drop(columns=["to_header"])
        oldRow.to_sql("quality_control", conn, index=False)
        conn.commit()
        recipe.conn = conn

        # ACT
        with pytest.raises(AllArcLinesSaturatedError):
            getattr(recipe, methodName)(*arguments)

        # ASSERT
        rows = conn.execute(
            "select qc_value, qc_flag, sof_name, obs_date_utc from quality_control where qc_name = ?",
            (SATURATED_LINES_QC,),
        ).fetchall()
        others = {name for (name,) in conn.execute("select qc_name from quality_control")}
    ((value, *rest),) = rows
    assert float(value) == 1.0
    assert rest == ["pass", "SYNTHETIC.sof", "2026-01-08T10:11:23"]
    assert others == {SATURATED_LINES_QC, "DETECTOR TEMP", "CPATH TEMP"}


def test_a_failed_qc_report_does_not_hide_the_saturation_error(monkeypatch: pytest.MonkeyPatch, log: Any) -> None:
    # ARRANGE
    errors: list[str] = []
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = SimpleNamespace(error=lambda message, **kwargs: errors.append(message))
    recipe.qc = qc_table().iloc[0:0]

    def locked_report() -> None:
        raise sqlite3.OperationalError("database is locked")

    monkeypatch.setattr(recipe, "report_output", locked_report)

    # ACT: NO ERROR ESCAPES, SO THE `raise` OF THE CALLER RAISES THE SATURATION ERROR
    recipe._report_saturated_arc(_all_saturated_error(log), "2026-01-08T10:11:23")

    # ASSERT
    assert len(errors) == 1
    assert "database is locked" in errors[0]


def test_the_saturation_error_survives_a_process_boundary() -> None:
    # ARRANGE
    error = AllArcLinesSaturatedError("all 4 arc lines are saturated", qc_table())

    # ACT: A COPY REBUILDS THE ERROR FROM __reduce__, AS PICKLE DOES
    copied = copy.copy(error)

    # ASSERT
    assert str(copied) == "all 4 arc lines are saturated"
    pd.testing.assert_frame_equal(copied.qc, error.qc)


class _RecordedError(Exception):
    """Stops a recipe once its dispersion mapper is built."""


@pytest.mark.parametrize(
    ("moduleName", "className", "frameAttribute", "methodName", "arguments"),
    [
        ("soxs_disp_solution", "soxs_disp_solution", "pinholeFrame", "_fit_dispersion_solution", (None,)),
        ("soxs_disp_solution", "soxs_disp_solution", "pinholeFrame", "_tune_dispersion_parameters", ()),
        ("soxs_spatial_solution", "soxs_spatial_solution", "multiPinholeFrame", "_fit_spatial_solution", ("d", "o")),
        (
            "soxs_spatial_solution",
            "soxs_spatial_solution",
            "multiPinholeFrame",
            "_tune_spatial_parameters",
            ([], "d", "o"),
        ),
    ],
)
def test_the_recipes_pass_the_mask_of_the_pinhole_frame_only(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    moduleName: str,
    className: str,
    frameAttribute: str,
    methodName: str,
    arguments: tuple[Any, ...],
) -> None:
    # ARRANGE: TWO RAW FRAMES WITH DIFFERENT SATURATED PIXELS. THE FIRST IS THE PINHOLE FRAME
    passed: dict[str, Any] = {}

    def build_mapper(**kwargs: Any) -> None:
        passed.update(kwargs)
        raise _RecordedError

    module = import_module(f"soxspipe.recipes.{moduleName}")
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "create_dispersion_map", build_mapper)
    monkeypatch.setattr(module, "create_dispersion_map", build_mapper, raising=False)
    recipeClass = getattr(module, className)
    recipe = recipeClass.__new__(recipeClass)
    recipe.log = log
    recipe.kw = lambda name: name
    recipe.settings = {}
    recipe.recipeSettings = {}
    recipe.polyOrders = False
    recipe.qc = recipe.products = None
    recipe.sofName = "SYNTHETIC"
    recipe.startNightDate = "2026-01-07"
    recipe.create2DMap = False
    recipe.slit_arc = None
    recipe.debug = False
    recipe.turnOffMP = True
    pinholeMask = _mask_with((20, 12))
    recipe.saturatedFrames = (saturated_frame(1.0, 1, pinholeMask), saturated_frame(2.0, 1, _mask_with((3, 3))))
    setattr(recipe, frameAttribute, SimpleNamespace(header={"MJDOBS": 1.0}))

    # ACT
    with pytest.raises(_RecordedError):
        getattr(recipe, methodName)(*arguments)

    # ASSERT
    assert np.array_equal(passed["saturatedMask"], pinholeMask)
