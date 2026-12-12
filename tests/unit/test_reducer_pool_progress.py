"""The bulk reduction progress bar moves once per finished SOF, not once per pool round (DY-2734)."""

from __future__ import annotations

import logging
import time
from concurrent.futures import Future
from importlib import import_module
from typing import Any

import pytest

from tests.factories.console_logging import TerminalStream, add_console_handler
from tests.unit.test_reducer_spawn_pool import (
    CRASH_COMMAND,
    TEST_POOL_TIMEOUT_SECONDS,
    _inputs,
    reduce_or_crash,
    unpicklable_in_worker,
)

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def bounded_pool(monkeypatch: pytest.MonkeyPatch) -> None:
    """Give the pool a deadline well under the ten hours of production, so a hung pool fails the test."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", TEST_POOL_TIMEOUT_SECONDS)


class _RecordingBar:
    """*a stand-in for tqdm that records every update and postfix, in order, and refuses to be pickled*"""

    def __init__(self, total: int = 0, **kwargs: Any) -> None:
        self.total = total
        self.events: list[tuple[str, Any]] = []

    def __reduce__(self) -> Any:
        # THE BAR LIVES IN THE PARENT PROCESS ONLY; PICKLING IT INTO A WORKER IS A BUG
        raise TypeError("the progress bar must never be pickled into a pool worker")

    def __enter__(self) -> _RecordingBar:
        return self

    def __exit__(self, *exceptionInfo: object) -> None:
        return None

    def update(self, n: int = 1) -> None:
        self.events.append(("update", n))

    def set_postfix_str(self, text: str = "", refresh: bool = True) -> None:
        self.events.append(("postfix", text))

    @property
    def updates(self) -> list[int]:
        return [value for kind, value in self.events if kind == "update"]

    @property
    def postfixes(self) -> list[str]:
        return [value for kind, value in self.events if kind == "postfix"]


@pytest.fixture
def recorded_bars(monkeypatch: pytest.MonkeyPatch) -> list[_RecordingBar]:
    """Replace tqdm with a recording bar, and return the list of bars the pool builds."""
    bars: list[_RecordingBar] = []

    def build(**kwargs: Any) -> _RecordingBar:
        bar = _RecordingBar(**kwargs)
        bars.append(bar)
        return bar

    monkeypatch.setattr("tqdm.tqdm", build)
    return bars


def _progress_task(reducerModule: Any, log: Any, count: int, bar: _RecordingBar) -> Any:
    """Return a pool task over ``count`` inputs whose progress goes to ``bar``."""
    return reducerModule._pool_task(
        reduce_or_crash,
        _inputs(*["ok"] * count),
        log,
        {},
        "unused-marker-directory",
        reducerModule._pool_progress(bar),
    )


class _FakeExecutor:
    """*an executor whose futures the test resolves itself, so nothing is spawned*"""

    def shutdown(self, *args: Any, **kwargs: Any) -> None:
        return None


def test_the_round_collector_moves_the_bar_once_per_finished_sof_and_counts_the_failure(log: Any) -> None:
    # ARRANGE: FOUR FINISHED FUTURES IN ONE ROUND, ONE OF THEM A FAILED SOF
    reducerModule = import_module("soxspipe.commonutils.reducer")
    bar = _RecordingBar(total=4)
    task = _progress_task(reducerModule, log, 4, bar)
    futures = {}
    for index in range(4):
        future: Future = Future()
        future.set_result({"status": "fail" if index == 2 else "pass", "sof": task.inputDicts[index]["sof"]})
        futures[future] = index

    # ACT
    outcome = reducerModule._collect_round(_FakeExecutor(), task, futures, [], TEST_POOL_TIMEOUT_SECONDS)

    # ASSERT
    assert sorted(outcome.resolved) == [0, 1, 2, 3]
    assert bar.updates == [1, 1, 1, 1]
    assert bar.postfixes == ["1 failed"]


def test_several_sofs_in_a_spawn_pool_move_the_bar_once_each(log: Any, recorded_bars: list[_RecordingBar]) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs("ok", "ok", "ok", "ok")

    # ACT
    results = reducerModule._run_in_spawn_pool(reduce_or_crash, inputDicts, 2, log)

    # ASSERT
    assert [result["status"] for result in results] == ["pass"] * 4
    assert len(recorded_bars) == 1
    assert recorded_bars[0].total == 4
    assert recorded_bars[0].updates == [1, 1, 1, 1]
    assert recorded_bars[0].postfixes == []


def test_crashed_sofs_and_retry_rounds_move_the_bar_once_per_sof_and_count_the_failures(
    log: Any, recorded_bars: list[_RecordingBar]
) -> None:
    # ARRANGE: ONE WORKER RUNS THE SOFS IN TURN, SO EACH CRASH BREAKS THE POOL AND THE REST RUN IN A RETRY ROUND
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs(CRASH_COMMAND, "ok", CRASH_COMMAND, "ok", "ok")

    # ACT
    results = reducerModule._run_in_spawn_pool(reduce_or_crash, inputDicts, 1, log)

    # ASSERT
    assert [result["status"] for result in results] == ["fail", "pass", "fail", "pass", "pass"]
    bar = recorded_bars[0]
    assert bar.updates == [1, 1, 1, 1, 1]
    assert sum(bar.updates) == bar.total
    assert bar.postfixes == ["1 failed", "2 failed"]


def test_timed_out_in_flight_sofs_each_move_the_bar_once_and_count_as_failed(log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    bar = _RecordingBar(total=3)
    task = _progress_task(reducerModule, log, 3, bar)

    # ACT
    reducerModule._settle_in_flight(task, [0, 1, 2], time.monotonic() - 1)

    # ASSERT
    assert bar.updates == [1, 1, 1]
    assert bar.postfixes == ["1 failed", "2 failed", "3 failed"]


def test_an_isolated_rerun_that_the_collector_already_reported_does_not_move_the_bar_twice(
    monkeypatch: pytest.MonkeyPatch, log: Any
) -> None:
    # ARRANGE: THE ISOLATION ROUND REPORTS ITS SOF, AS THE REAL COLLECTOR DOES, THEN THE SETTLE STEP SETTLES IT AGAIN
    reducerModule = import_module("soxspipe.commonutils.reducer")
    bar = _RecordingBar(total=2)
    task = _progress_task(reducerModule, log, 2, bar)

    def isolated_round(roundTask: Any, indexes: list[int], poolSize: int, timeout: float) -> Any:
        resolved = {index: {"status": "pass", "sof": roundTask.inputDicts[index]["sof"]} for index in indexes}
        for index, result in resolved.items():
            roundTask.report(index, result)
        return reducerModule._round_outcome(resolved, [], [])

    monkeypatch.setattr(reducerModule, "_run_pool_round", isolated_round)

    # ACT
    settled = reducerModule._settle_in_flight(task, [0, 1], time.monotonic() + TEST_POOL_TIMEOUT_SECONDS)

    # ASSERT
    assert sorted(settled) == [0, 1]
    assert bar.updates == [1, 1]


def test_a_task_without_progress_reports_nothing(log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    task = reducerModule._pool_task(reduce_or_crash, _inputs("ok"), log, {}, "unused-marker-directory")

    # ACT / ASSERT: NO PROGRESS OBJECT, SO THE REPORT IS A NO-OP AND RAISES NOTHING
    task.report(0, {"status": "fail"})


def test_the_main_loop_deadline_moves_the_bar_once_per_sof_and_counts_each_as_failed(
    monkeypatch: pytest.MonkeyPatch, log: Any, recorded_bars: list[_RecordingBar]
) -> None:
    # ARRANGE: THE DEADLINE HAS PASSED BEFORE THE FIRST ROUND, SO THE MAIN LOOP SETTLES EVERY SOF ITSELF
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", 0)

    # ACT
    results = reducerModule._run_in_spawn_pool(reduce_or_crash, _inputs("ok", "ok"), 2, log)

    # ASSERT
    assert {result["error_message"] for result in results} == {reducerModule.WORKER_TIMEOUT_MESSAGE}
    assert recorded_bars[0].updates == [1, 1]
    assert recorded_bars[0].postfixes == ["1 failed", "2 failed"]


def test_a_batch_whose_workers_cannot_start_moves_the_bar_once_per_sof_and_counts_each_as_failed(
    log: Any, recorded_bars: list[_RecordingBar]
) -> None:
    # ARRANGE: THE FUNCTION CANNOT BE UNPICKLED, SO NO TASK STARTS AND THE MAIN LOOP FAILS EVERY SOF
    reducerModule = import_module("soxspipe.commonutils.reducer")

    # ACT
    results = reducerModule._run_in_spawn_pool(unpicklable_in_worker(), _inputs("ok", "ok"), 2, log)

    # ASSERT
    assert {result["error_message"] for result in results} == {reducerModule.WORKER_START_MESSAGE}
    assert recorded_bars[0].updates == [1, 1]
    assert recorded_bars[0].postfixes == ["1 failed", "2 failed"]


def test_a_parent_error_logged_while_the_bar_is_open_starts_on_a_cleared_line(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: A REAL TQDM BAR AND A CONSOLE HANDLER SHARE ONE TERMINAL; THE CRASH MAKES THE PARENT LOG AN ERROR
    reducerModule = import_module("soxspipe.commonutils.reducer")
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stderr", terminal)
    parentLog = logging.getLogger("dy2734.parent")
    monkeypatch.setattr(parentLog, "propagate", False)
    consoleHandler = add_console_handler(parentLog, terminal)
    crashMessage = reducerModule.WORKER_CRASH_MESSAGE

    # ACT
    try:
        results = reducerModule._run_in_spawn_pool(reduce_or_crash, _inputs("ok", CRASH_COMMAND), 1, parentLog)
    finally:
        parentLog.removeHandler(consoleHandler)

    # ASSERT: TQDM CLEARED ITS BAR WITH A CARRIAGE RETURN BEFORE THE ERROR, SO THE ERROR IS NOT APPENDED TO THE BAR
    output = terminal.getvalue()
    assert [result["status"] for result in results] == ["pass", "fail"]
    assert crashMessage in output
    assert output[output.index(crashMessage) - 1] == "\r"
    assert "1 failed" in output


def test_a_forwarded_worker_error_written_while_a_bar_is_open_starts_on_a_cleared_line(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: A REAL TQDM BAR AND A CONSOLE HANDLER SHARE ONE TERMINAL, AS IN THE POOL
    from tqdm import tqdm

    from soxspipe.commonutils.terminal_lines import log_lines_beside_progress_bars

    reducerModule = import_module("soxspipe.commonutils.reducer")
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stderr", terminal)
    parentLog = logging.getLogger("dy2734.forwarded")
    monkeypatch.setattr(parentLog, "propagate", False)
    consoleHandler = add_console_handler(parentLog, terminal)
    record = logging.LogRecord("dy2734.forwarded", logging.ERROR, __file__, 1, "FORWARDED-WORKER-ERROR", None, None)

    # ACT
    try:
        with tqdm(total=2) as bar, log_lines_beside_progress_bars():
            bar.update(1)
            reducerModule._parent_log_forwarder().emit(record)
            bar.update(1)
    finally:
        parentLog.removeHandler(consoleHandler)

    # ASSERT
    output = terminal.getvalue()
    assert output[output.index("FORWARDED-WORKER-ERROR") - 1] == "\r"
