"""The bulk reduction pool survives a worker killed by a signal (DY-1615)."""

from __future__ import annotations

import contextlib
import multiprocessing
import os
import signal
import time
from importlib import import_module
from pathlib import Path
from typing import Any

import pytest

from tests.factories import logging_settings

pytestmark = pytest.mark.unit

# A CRASHED WORKER USED TO LEAVE THE PARENT WAITING FOR TEN HOURS, SO ANY TEST THAT RETURNS IS FAST
MAX_POOL_SECONDS = 60
# THE POOL'S OWN DEADLINE IS THE BOUND ON EVERY TEST HERE: A REGRESSION FAILS AFTER THIS LONG INSTEAD OF HANGING CI
TEST_POOL_TIMEOUT_SECONDS = 150
# LONG ENOUGH FOR A SPAWNED WORKER TO START AND WRITE ITS PID FILE ON A LOADED CI RUNNER
SHORT_POOL_TIMEOUT_SECONDS = 15
PROCESS_EXIT_SECONDS = 10
CRASH_COMMAND = "crash"
SIBLING_COMMAND = "sibling"
# LONGER THAN THE POOL DEADLINE: THE FIRST ATTEMPT OF THE SIBLING NEVER RETURNS, SO ONLY A RERUN CAN PASS IT
SIBLING_FIRST_ATTEMPT_SECONDS = 600
# A SPAWNED WORKER ON A LOADED CI RUNNER CAN TAKE TENS OF SECONDS TO START, AND THE CRASH MUST COME AFTER IT
SIGNAL_WAIT_SECONDS = 90
LATE_SPAWN_SECONDS = 1
# ROOM FOR THE BROKEN ROUND AND TWO COLD-START RERUNS ON A LOADED RUNNER. A CRASH THE POOL SEES ENDS THE TEST FAR SOONER
SHORT_BREAK_TIMEOUT_SECONDS = 120


@pytest.fixture(autouse=True)
def bounded_pool(monkeypatch: pytest.MonkeyPatch) -> int:
    """Give the pool a deadline well under the ten hours of production, so a hung pool fails the test.

    Return the production deadline.
    """
    reducerModule = import_module("soxspipe.commonutils.reducer")
    productionTimeout = reducerModule.POOL_TIMEOUT_SECONDS
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", TEST_POOL_TIMEOUT_SECONDS)
    return productionTimeout


def reduce_or_crash(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Return a pass result, or kill this worker with SIGSEGV when the command asks for it."""
    if inputDict["command"] == CRASH_COMMAND:
        os.kill(os.getpid(), signal.SIGSEGV)
    return {"status": "pass", "sof": inputDict["sof"], "worker": os.getpid(), "error_message": None, **kwargs}


def return_an_unpicklable_result(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Return a result that cannot be sent back to the parent process."""
    return {"status": "pass", "sof": inputDict["sof"], "unpicklable": lambda: None}


def report_start_method(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Return the start method this worker process was created with, and the keyword arguments it was given."""
    return {"status": "pass", "sof": inputDict["sof"], "startMethod": multiprocessing.get_start_method(), **kwargs}


def sleep_after_recording_pid(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Write this worker's PID to the path in the input, then sleep far longer than any test waits."""
    Path(inputDict["pidPath"]).write_text(str(os.getpid()))
    time.sleep(600)
    return {"status": "pass", "sof": inputDict["sof"]}


def crash_after_sibling_starts(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Crash once the sibling task has started, or be the sibling: signal, wait to be killed, and pass when rerun."""
    signalPath = Path(inputDict["signalPath"])
    if inputDict["command"] == SIBLING_COMMAND:
        isRerun = signalPath.exists()
        signalPath.write_text("started")
        if not isRerun:
            # THE FIRST ATTEMPT MUST NEVER RETURN: HOWEVER LONG THE CRASHED WORKER TAKES TO DIE, THE BROKEN POOL KILLS
            # THIS WORKER. A POOL THAT NEVER BREAKS HITS ITS DEADLINE AND THE TEST FAILS
            time.sleep(SIBLING_FIRST_ATTEMPT_SECONDS)
        return {
            "status": "pass",
            "sof": inputDict["sof"],
            "error_message": None,
            "overwrite": inputDict.get("overwrite"),
        }
    deadline = time.monotonic() + SIGNAL_WAIT_SECONDS
    while not signalPath.exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    os.kill(os.getpid(), signal.SIGSEGV)
    return {"status": "pass", "sof": inputDict["sof"]}


def print_warn_and_fail(
    inputDict: dict[str, Any], log: Any, settings: dict[str, Any], logQueue: Any, **kwargs: Any
) -> dict[str, Any]:
    """Print a plain line, then log a warning and an error to a recipe log, with the worker's logger set up as the real
    worker does. ``inputDict["sof"]`` is the product path the recipe log sits beside."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    toolkit = import_module("soxspipe.commonutils.toolkit")
    workerLog = reducerModule._worker_log(log, settings, logQueue)
    toolkit.add_recipe_logger(workerLog, inputDict["sof"])
    try:
        print("PLAIN-PRINT-MARKER", flush=True)
        workerLog.warning("WARNING-MARKER")
        workerLog.error("ERROR-MARKER")
    finally:
        toolkit.remove_recipe_logger(workerLog)
    return {"status": "pass", "sof": inputDict["sof"], "error_message": None}


def _fail_on_unpickle() -> None:
    """Raise when a worker unpickles the object that names this function."""
    raise RuntimeError("the worker cannot unpickle this")


class unpicklable_in_worker:
    """A callable that pickles in the parent but raises when a spawned worker unpickles it."""

    def __reduce__(self) -> tuple[Any, tuple[()]]:
        return (_fail_on_unpickle, ())

    def __call__(self, inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
        return {"status": "pass", "sof": inputDict["sof"]}


def _is_alive(pid: int) -> bool:
    """Return whether a process with this PID exists."""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    return True


def _kill_recorded_worker(pidPath: Path) -> None:
    """Kill the worker whose PID a task recorded, if it is still there, so a failed test leaks nothing."""
    if not pidPath.exists():
        return
    with contextlib.suppress(ProcessLookupError):
        os.kill(int(pidPath.read_text()), signal.SIGKILL)


def _wait_for_file(path: Path) -> None:
    """Wait until a worker has written a file, or fail the test."""
    deadline = time.monotonic() + SIGNAL_WAIT_SECONDS
    while not path.exists():
        assert time.monotonic() < deadline, f"{path} was never written"
        time.sleep(0.05)


def _inputs(*commands: str) -> list[dict[str, str]]:
    """Return one input dictionary per command."""
    return [{"sof": f"/workspace/sof/{index}.sof", "command": command} for index, command in enumerate(commands)]


def test_workers_killed_by_a_signal_fail_only_their_own_sofs_and_the_batch_finishes(log: Any) -> None:
    # ARRANGE: ONE WORKER RUNS THE SOFS IN TURN. THE FIRST CRASH BREAKS THE POOL AT ONCE; THE SECOND FALLS AFTER A
    # PASS IN THE NEXT POOL, AND THE LAST TWO NEVER STARTED BEFORE IT
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs(CRASH_COMMAND, "ok", CRASH_COMMAND, "ok", "ok")
    startTime = time.monotonic()

    # ACT
    results = reducerModule._run_in_spawn_pool(reduce_or_crash, inputDicts, 1, log)

    # ASSERT
    assert time.monotonic() - startTime < MAX_POOL_SECONDS
    assert [result["sof"] for result in results] == [inputDict["sof"] for inputDict in inputDicts]
    assert [result["status"] for result in results] == ["fail", "pass", "fail", "pass", "pass"]
    for crashIndex in (0, 2):
        assert results[crashIndex]["error_message"] == reducerModule.WORKER_CRASH_MESSAGE
        assert results[crashIndex]["qcTable"] is None
        assert any(level == "error" and inputDicts[crashIndex]["sof"] in message for level, message in log.messages)


def test_spawned_workers_keep_the_input_order_pass_keyword_arguments_and_leave_the_global_start_method(
    log: Any,
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs("ok", "ok", "ok", "ok", "ok", "ok")
    # FIX THE DEFAULT CONTEXT FIRST: ANY LOCK OR QUEUE MADE DURING THE CALL FIXES IT TO THE PLATFORM DEFAULT,
    # SO A BEFORE VALUE OF None WOULD MAKE THIS TEST DEPEND ON WHICH TESTS RAN EARLIER IN THE WORKER
    startMethodBefore = multiprocessing.get_start_method()

    # ACT
    results = reducerModule._run_in_spawn_pool(report_start_method, inputDicts, 3, log, recipe="mbias")

    # ASSERT
    assert [result["sof"] for result in results] == [inputDict["sof"] for inputDict in inputDicts]
    assert {result["recipe"] for result in results} == {"mbias"}
    assert {result["startMethod"] for result in results} == {"spawn"}
    assert multiprocessing.get_start_method(allow_none=True) == startMethodBefore


def test_a_result_that_cannot_be_sent_back_fails_its_sof_with_a_string_message(log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs("ok")

    # ACT
    results = reducerModule._run_in_spawn_pool(return_an_unpicklable_result, inputDicts, 1, log)

    # ASSERT
    assert results[0]["status"] == "fail"
    assert isinstance(results[0]["error_message"], str)
    assert results[0]["error_message"]


def test_every_sof_fails_instead_of_looping_when_the_workers_cannot_start(log: Any) -> None:
    # ARRANGE: THE FUNCTION CANNOT BE UNPICKLED, SO EVERY WORKER DIES BEFORE IT STARTS A TASK
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = _inputs("ok", "ok")

    # ACT
    results = reducerModule._run_in_spawn_pool(unpicklable_in_worker(), inputDicts, 2, log)

    # ASSERT
    assert [result["status"] for result in results] == ["fail", "fail"]
    assert {result["error_message"] for result in results} == {reducerModule.WORKER_START_MESSAGE}


def test_an_empty_batch_returns_no_results_without_starting_a_pool(log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")

    # ACT
    results = reducerModule._run_in_spawn_pool(reduce_or_crash, [], 2, log)

    # ASSERT
    assert results == []


def test_a_sibling_task_in_flight_when_another_worker_crashes_is_run_again_over_its_own_product_and_passes(
    tmp_path: Path, log: Any
) -> None:
    # ARRANGE: TWO WORKERS. THE CRASHER WAITS UNTIL THE SIBLING IS RUNNING, SO BOTH ARE IN FLIGHT AT THE CRASH, AND
    # THE SIBLING'S FIRST ATTEMPT MAY HAVE LEFT A PRODUCT
    reducerModule = import_module("soxspipe.commonutils.reducer")
    signalPath = str(tmp_path / "sibling-started")
    inputDicts = [
        {"sof": "/workspace/sof/crasher.sof", "command": CRASH_COMMAND, "signalPath": signalPath},
        {"sof": "/workspace/sof/sibling.sof", "command": SIBLING_COMMAND, "signalPath": signalPath},
    ]

    # ACT
    results = reducerModule._run_in_spawn_pool(crash_after_sibling_starts, inputDicts, 2, log)

    # ASSERT
    assert [result["sof"] for result in results] == [inputDict["sof"] for inputDict in inputDicts]
    assert [result["status"] for result in results] == ["fail", "pass"]
    assert results[0]["error_message"] == reducerModule.WORKER_CRASH_MESSAGE
    # THE RERUN OVERWRITES, SO A PRODUCT OF THE FIRST ATTEMPT IS NOT TAKEN FOR A FINISHED ONE
    assert results[1]["overwrite"] is True
    assert "overwrite" not in inputDicts[1]


def test_a_worker_that_the_pool_spawned_late_and_then_crashed_still_breaks_the_pool(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    # ARRANGE: THE EXECUTOR WAKES ITS MANAGER THREAD BEFORE IT SPAWNS THE SECOND WORKER. WHEN THE MANAGER RUNS FIRST,
    # IT WAITS ON THE FIRST WORKER ONLY. DELAYING THE SPAWN MAKES THAT ORDER CERTAIN, AND THE CRASHER IS THE LATE WORKER
    reducerModule = import_module("soxspipe.commonutils.reducer")
    from concurrent.futures import ProcessPoolExecutor

    spawn = ProcessPoolExecutor._spawn_process

    def spawn_second_worker_late(executor: ProcessPoolExecutor) -> None:
        if executor._processes:
            time.sleep(LATE_SPAWN_SECONDS)
        spawn(executor)

    monkeypatch.setattr(ProcessPoolExecutor, "_spawn_process", spawn_second_worker_late)
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", SHORT_BREAK_TIMEOUT_SECONDS)
    signalPath = str(tmp_path / "sibling-started")
    inputDicts = [
        {"sof": "/workspace/sof/sibling.sof", "command": SIBLING_COMMAND, "signalPath": signalPath},
        {"sof": "/workspace/sof/crasher.sof", "command": CRASH_COMMAND, "signalPath": signalPath},
    ]

    # ACT
    startTime = time.monotonic()
    results = reducerModule._run_in_spawn_pool(crash_after_sibling_starts, inputDicts, 2, log)

    # ASSERT: THE CRASH IS SEEN AS A BREAK, SO THE SIBLING IS RUN AGAIN AND PASSES INSTEAD OF WAITING FOR THE DEADLINE
    assert time.monotonic() - startTime < MAX_POOL_SECONDS
    assert [result["status"] for result in results] == ["pass", "fail"]
    assert results[0]["overwrite"] is True
    assert results[1]["error_message"] == reducerModule.WORKER_CRASH_MESSAGE


@pytest.mark.parametrize(
    ("extraKeys", "expectedOverwrite"),
    [
        ({"productExisted": True}, None),
        ({"productExisted": True, "overwrite": True}, True),
        ({"productExisted": False}, True),
    ],
    ids=["product-before-dispatch", "interrupted-or-overwrite-run", "no-product-before-dispatch"],
)
def test_an_isolated_rerun_overwrites_only_a_product_that_the_killed_attempt_can_have_written(
    monkeypatch: pytest.MonkeyPatch, log: Any, extraKeys: dict[str, Any], expectedOverwrite: bool | None
) -> None:
    # ARRANGE: THE SIBLING WAS RUNNING WHEN THE CRASHER BROKE THE POOL. EACH ISOLATED ROUND RUNS IN-PROCESS: THE
    # CRASHER CRASHES AGAIN, AND THE SIBLING PASSES WITH THE OVERWRITE CHOICE ITS ISOLATED INPUT CARRIES
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = [
        {"sof": "/workspace/sof/crasher.sof", "command": CRASH_COMMAND},
        {"sof": "/workspace/sof/sibling.sof", "command": SIBLING_COMMAND, **extraKeys},
    ]
    isolatedRounds = []

    def run_isolated_round(task: Any, indexes: list[int], poolSize: int, timeout: float) -> Any:
        isolatedRounds.append((list(indexes), poolSize))
        (index,) = indexes
        inputDict = task.inputDicts[index]
        if inputDict["command"] == CRASH_COMMAND:
            return reducerModule._round_outcome({}, [], [index])
        result = {"status": "pass", "sof": inputDict["sof"], "overwrite": inputDict.get("overwrite")}
        return reducerModule._round_outcome({index: result}, [], [])

    monkeypatch.setattr(reducerModule, "_run_pool_round", run_isolated_round)
    task = reducerModule._pool_task(crash_after_sibling_starts, inputDicts, log, {}, "unused-marker-directory")

    # ACT
    settled = reducerModule._settle_in_flight(task, [0, 1], time.monotonic() + TEST_POOL_TIMEOUT_SECONDS)

    # ASSERT: A PRODUCT THAT WAS THERE BEFORE THE BATCH IS NOT THE KILLED ATTEMPT'S, SO ITS REFUSAL STANDS
    assert isolatedRounds == [([0], 1), ([1], 1)]
    assert settled[0]["error_message"] == reducerModule.WORKER_CRASH_MESSAGE
    assert settled[1]["status"] == "pass"
    assert settled[1]["overwrite"] is expectedOverwrite


def test_the_default_pool_deadline_is_ten_hours(bounded_pool: int) -> None:
    # ASSERT: THE FIXTURE RETURNS THE DEADLINE IT FOUND BEFORE IT SHORTENED IT FOR THE TEST
    assert bounded_pool == 36000


def test_a_sleeping_worker_is_stopped_and_its_sof_fails_when_the_pool_times_out(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", SHORT_POOL_TIMEOUT_SECONDS)
    pidPath = tmp_path / "worker.pid"
    inputDicts = [{"sof": "/workspace/sof/slow.sof", "command": "ok", "pidPath": str(pidPath)}]
    startTime = time.monotonic()

    # ACT
    try:
        results = reducerModule._run_in_spawn_pool(sleep_after_recording_pid, inputDicts, 1, log)

        # ASSERT: BEFORE THE CLEANUP, WHICH WOULD HIDE A LEAKED WORKER
        assert pidPath.exists()
        assert not _is_alive(int(pidPath.read_text()))
    finally:
        _kill_recorded_worker(pidPath)
    assert time.monotonic() - startTime < MAX_POOL_SECONDS
    assert results[0]["status"] == "fail"
    assert results[0]["error_message"] == reducerModule.WORKER_TIMEOUT_MESSAGE


def test_an_interrupt_stops_the_workers_and_is_raised_again(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    # ARRANGE: THE INTERRUPT ARRIVES WHILE THE WORKER IS RUNNING
    reducerModule = import_module("soxspipe.commonutils.reducer")
    import concurrent.futures

    pidPath = tmp_path / "worker.pid"

    def interrupt_once_started(futures: Any, timeout: float | None = None) -> Any:
        _wait_for_file(pidPath)
        raise KeyboardInterrupt

    # THIS REACHES THE POOL BECAUSE _collect_round IMPORTS as_completed INSIDE THE FUNCTION, AT CALL TIME
    monkeypatch.setattr(concurrent.futures, "as_completed", interrupt_once_started)
    inputDicts = [{"sof": "/workspace/sof/slow.sof", "command": "ok", "pidPath": str(pidPath)}]

    # ACT
    try:
        with pytest.raises(KeyboardInterrupt):
            reducerModule._run_in_spawn_pool(sleep_after_recording_pid, inputDicts, 1, log)

        # ASSERT: BEFORE THE CLEANUP, WHICH WOULD HIDE A LEAKED WORKER
        assert pidPath.exists()
        assert not _is_alive(int(pidPath.read_text()))
    finally:
        _kill_recorded_worker(pidPath)


def _task(reducerModule: Any, log: Any, count: int) -> Any:
    """Return a pool task over ``count`` inputs, for tests that call the settling step directly."""
    return reducerModule._pool_task(reduce_or_crash, _inputs(*["ok"] * count), log, {}, "unused-marker-directory")


def _forbid_pool_rounds(monkeypatch: pytest.MonkeyPatch, reducerModule: Any) -> None:
    """Make any attempt to run a pool round fail the test."""

    def refuse_round(*args: Any, **kwargs: Any) -> Any:
        raise AssertionError("a pool round was started")

    monkeypatch.setattr(reducerModule, "_run_pool_round", refuse_round)


def test_in_flight_sofs_fail_as_timed_out_without_a_pool_when_the_deadline_has_passed(
    monkeypatch: pytest.MonkeyPatch, log: Any
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    _forbid_pool_rounds(monkeypatch, reducerModule)
    task = _task(reducerModule, log, 3)

    # ACT
    settled = reducerModule._settle_in_flight(task, [0, 1, 2], time.monotonic() - 1)

    # ASSERT
    assert sorted(settled) == [0, 1, 2]
    assert {result["error_message"] for result in settled.values()} == {reducerModule.WORKER_TIMEOUT_MESSAGE}
    assert sum("deadline" in message for level, message in log.messages if level == "error") == 3


def test_a_lone_in_flight_sof_is_taken_to_be_the_crasher_without_a_second_run(
    monkeypatch: pytest.MonkeyPatch, log: Any
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    _forbid_pool_rounds(monkeypatch, reducerModule)
    task = _task(reducerModule, log, 4)

    # ACT
    settled = reducerModule._settle_in_flight(task, [3], time.monotonic() + TEST_POOL_TIMEOUT_SECONDS)

    # ASSERT
    assert settled[3]["error_message"] == reducerModule.WORKER_CRASH_MESSAGE


def test_an_isolated_sof_whose_pool_cannot_start_fails_with_the_start_message(
    monkeypatch: pytest.MonkeyPatch, log: Any
) -> None:
    # ARRANGE: THE ISOLATION POOL BREAKS BEFORE THE SOF ENTERS ITS FUNCTION, SO IT IS NEITHER RESOLVED NOR IN FLIGHT
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(
        reducerModule,
        "_run_pool_round",
        lambda task, indexes, poolSize, timeout: reducerModule._round_outcome({}, list(indexes), []),
    )
    task = _task(reducerModule, log, 2)

    # ACT
    settled = reducerModule._settle_in_flight(task, [0, 1], time.monotonic() + TEST_POOL_TIMEOUT_SECONDS)

    # ASSERT
    assert {result["error_message"] for result in settled.values()} == {reducerModule.WORKER_START_MESSAGE}


def test_a_worker_warning_reaches_the_log_files_but_not_the_terminal_while_a_worker_error_does(
    tmp_path: Path, log: Any, capfd: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE: THE PARENT'S CONSOLE HANDLER IS THE ONLY TERMINAL OUTPUT, AS IN A REAL RUN (DY-2728)
    import logging
    import sys

    reducerModule = import_module("soxspipe.commonutils.reducer")
    settings = logging_settings(tmp_path / "worker.log")
    parentLog = logging.getLogger("fundamentals.logs")
    consoleHandler = logging.StreamHandler(sys.stdout)
    parentLog.addHandler(consoleHandler)
    sessionLogPath = tmp_path / "soxspipe.log"
    sessionLogHandler = logging.FileHandler(sessionLogPath)
    logging.getLogger().addHandler(sessionLogHandler)
    productPath = tmp_path / "product" / "PRODUCT.fits"

    # ACT
    try:
        with reducerModule._worker_log_queue(parentLog) as logQueue:
            reducerModule._run_in_spawn_pool(
                print_warn_and_fail,
                [{"sof": str(productPath), "command": "ok"}],
                1,
                parentLog,
                settings=settings,
                logQueue=logQueue,
            )
    finally:
        parentLog.removeHandler(consoleHandler)
        logging.getLogger().removeHandler(sessionLogHandler)
        sessionLogHandler.close()

    # ASSERT
    terminalText = "".join(capfd.readouterr())
    assert "WARNING-MARKER" not in terminalText
    assert "ERROR-MARKER" in terminalText
    assert "PLAIN-PRINT-MARKER" not in terminalText
    recipeLogText = (tmp_path / "product" / "PRODUCT.log").read_text()
    assert "WARNING-MARKER" in recipeLogText
    assert "ERROR-MARKER" not in recipeLogText
    assert "ERROR-MARKER" in (tmp_path / "product" / "PRODUCT_ERROR.log").read_text()
    assert "WARNING-MARKER" in sessionLogPath.read_text()
