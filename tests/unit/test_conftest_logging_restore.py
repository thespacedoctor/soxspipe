"""The conftest restores process-wide logging state after each test, so one test's logging cannot leak into the next.

A leaked ``print`` level made `reducer._worker_log` skip its queue handler in a later test on the same xdist worker
(DY-2708), and a leaked ``consoleLog`` handler on ``py.warnings`` broke a console test (DY-2703).
"""

from __future__ import annotations

import io
import logging

import pytest
from fundamentals.logs import addLoggingLevel

from tests.conftest import restored_logging_state

pytestmark = pytest.mark.unit

TEST_LEVEL_NAME = "DY2708PROBE"
TEST_LEVEL_NUMBER = logging.INFO + 3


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
        rootLogger.setLevel(levelBefore + 7)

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


def test_the_print_level_does_not_reach_the_next_test_part_one(file_logger: tuple[logging.Logger, object]) -> None:
    # ARRANGE
    log, _ = file_logger

    # ACT
    hasPrint = hasattr(log, "print")

    # ASSERT
    assert hasPrint


def test_the_print_level_does_not_reach_the_next_test_part_two() -> None:
    # ACT
    hasPrint = hasattr(logging.getLoggerClass(), "print")

    # ASSERT
    assert not hasPrint
