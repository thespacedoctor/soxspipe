"""The conftest restores process-wide logging state after each test, so one test's logging cannot leak into the next.

A leaked ``print`` level made `reducer._worker_log` skip its queue handler in a later test on the same xdist worker
(DY-2708), and a leaked ``consoleLog`` handler on ``py.warnings`` broke a console test (DY-2703).
"""

from __future__ import annotations

import io
import logging
import subprocess
import sys
from pathlib import Path

import pytest
from fundamentals.logs import addLoggingLevel

from tests.conftest import restored_logging_state

pytestmark = pytest.mark.unit

TEST_LEVEL_NAME = "PROBELEVEL"
# A NUMBER NO STANDARD OR SOXSPIPE LEVEL USES, SO THE PROBE LEVEL ADDS A NEW NAME FOR IT
TEST_LEVEL_NUMBER = logging.INFO + 3
ROOT_LEVEL_CHANGE = 7
LEAK_CHECK_FIXTURE = "detach_recipe_handlers_from_the_warnings_logger"
RESTORE_FIXTURE = "restore_process_wide_logging_state"
PLAN_TEST_NAME = "test_the_root_level_is_restored"


def _console_handler() -> logging.Handler:
    handler = logging.StreamHandler(io.StringIO())
    handler.set_name("consoleLog")
    return handler


def test_the_handler_lists_are_restored_after_a_test_adds_console_log() -> None:
    # ARRANGE
    rootLogger = logging.getLogger()
    warningsLogger = logging.getLogger("py.warnings")
    rootHandlersBefore = list(rootLogger.handlers)
    warningsHandlersBefore = list(warningsLogger.handlers)

    # ACT
    with restored_logging_state():
        warningsLogger.addHandler(_console_handler())
        rootLogger.addHandler(_console_handler())

    # ASSERT
    assert warningsLogger.handlers == warningsHandlersBefore
    assert rootLogger.handlers == rootHandlersBefore


def test_a_handler_a_test_removes_from_root_is_put_back() -> None:
    # ARRANGE
    rootLogger = logging.getLogger()
    keptHandler = logging.NullHandler()
    rootLogger.addHandler(keptHandler)

    # ACT
    try:
        with restored_logging_state():
            rootLogger.removeHandler(keptHandler)
        isRestored = keptHandler in rootLogger.handlers
    finally:
        rootLogger.removeHandler(keptHandler)

    # ASSERT
    assert isRestored


def test_the_root_level_is_restored() -> None:
    # ARRANGE
    rootLogger = logging.getLogger()
    levelBefore = rootLogger.level

    # ACT
    with restored_logging_state():
        rootLogger.setLevel(levelBefore + ROOT_LEVEL_CHANGE)

    # ASSERT
    assert rootLogger.level == levelBefore


def test_a_custom_logging_level_added_during_a_test_is_removed() -> None:
    # ARRANGE
    methodName = TEST_LEVEL_NAME.lower()

    # ACT
    with restored_logging_state():
        addLoggingLevel(TEST_LEVEL_NAME, TEST_LEVEL_NUMBER)
        wasAdded = hasattr(logging.getLoggerClass(), methodName)

    # ASSERT
    assert wasAdded
    assert not hasattr(logging, TEST_LEVEL_NAME)
    assert not hasattr(logging, methodName)
    assert not hasattr(logging.getLoggerClass(), methodName)
    assert TEST_LEVEL_NAME not in logging.getLevelNamesMapping()
    assert logging.getLevelName(TEST_LEVEL_NUMBER) == f"Level {TEST_LEVEL_NUMBER}"


def test_the_recipe_handler_leak_check_tears_down_before_the_logging_restore() -> None:
    # ARRANGE
    repositoryRoot = Path(__file__).resolve().parents[2]
    command = [
        sys.executable,
        "-m",
        "pytest",
        "--setup-plan",
        "-p",
        "no:cacheprovider",
        f"{__file__}::{PLAN_TEST_NAME}",
    ]

    # ACT
    plan = subprocess.run(command, cwd=repositoryRoot, capture_output=True, text=True, check=False).stdout  # noqa: S603
    teardowns = [line.split()[-1] for line in plan.splitlines() if line.strip().startswith("TEARDOWN F")]

    # ASSERT
    # THE RESTORE WOULD REMOVE A LEAKED RECIPE HANDLER BEFORE THE CHECK COULD SEE IT
    assert teardowns.index(LEAK_CHECK_FIXTURE) < teardowns.index(RESTORE_FIXTURE)
