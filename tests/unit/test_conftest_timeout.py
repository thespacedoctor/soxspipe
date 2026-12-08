"""*tests for the per-test timeout that the test suite applies when pytest-timeout is installed (DY-2645)*"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from tests.conftest import DEFAULT_TEST_TIMEOUT_SECONDS, apply_default_timeout, exempt_real_data_from_timeout

pytestmark = pytest.mark.unit


def _config(*, hasTimeoutPlugin: bool, timeout: float | None = None) -> SimpleNamespace:
    """Return a stand-in for the pytest config with or without the pytest-timeout option."""
    option = SimpleNamespace(timeout=timeout) if hasTimeoutPlugin else SimpleNamespace()
    pluginManager = SimpleNamespace(hasplugin=lambda name: hasTimeoutPlugin and name == "timeout")
    return SimpleNamespace(option=option, pluginmanager=pluginManager)


@pytest.fixture(autouse=True)
def no_timeout_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    """Remove the environment variable that pytest-timeout reads."""
    monkeypatch.delenv("PYTEST_TIMEOUT", raising=False)


def test_the_default_timeout_is_300_seconds() -> None:
    assert DEFAULT_TEST_TIMEOUT_SECONDS == 300


def test_a_run_without_a_timeout_gets_the_default_when_the_plugin_is_installed() -> None:
    # ARRANGE
    config = _config(hasTimeoutPlugin=True)

    # ACT
    apply_default_timeout(config)

    # ASSERT
    assert config.option.timeout == DEFAULT_TEST_TIMEOUT_SECONDS


@pytest.mark.parametrize("chosen", [10, 0])
def test_a_timeout_chosen_by_the_caller_is_kept(chosen: float) -> None:
    # ARRANGE
    config = _config(hasTimeoutPlugin=True, timeout=chosen)

    # ACT
    apply_default_timeout(config)

    # ASSERT
    assert config.option.timeout == chosen


def test_the_timeout_environment_variable_is_kept(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    monkeypatch.setenv("PYTEST_TIMEOUT", "45")
    config = _config(hasTimeoutPlugin=True)

    # ACT
    apply_default_timeout(config)

    # ASSERT
    assert config.option.timeout is None


def test_a_run_without_the_plugin_is_left_alone() -> None:
    # ARRANGE
    config = _config(hasTimeoutPlugin=False)

    # ACT
    apply_default_timeout(config)

    # ASSERT
    assert not hasattr(config.option, "timeout")


def _item(*markerNames: str) -> SimpleNamespace:
    """Return a stand-in for a collected test that holds the named markers and records the markers added to it."""
    added = []
    return SimpleNamespace(
        markerNames=set(markerNames),
        added=added,
        get_closest_marker=lambda name: name if name in markerNames else None,
        add_marker=added.append,
    )


def test_a_real_data_test_runs_without_a_timeout_when_the_plugin_is_installed(
    request: pytest.FixtureRequest,
) -> None:
    # ARRANGE (--strict-markers REJECTS THE `timeout` MARK UNLESS THE PLUGIN, WHICH SOME ENVIRONMENTS LACK, DECLARES IT)
    request.config.addinivalue_line("markers", "timeout(seconds): the pytest-timeout mark")
    config = _config(hasTimeoutPlugin=True)
    item = _item("real_data")

    # ACT
    exempt_real_data_from_timeout(config, [item])

    # ASSERT
    assert [(mark.name, mark.args) for mark in item.added] == [("timeout", (0,))]


@pytest.mark.parametrize("markerNames", [("unit",), ("real_data", "timeout")], ids=["offline", "own timeout"])
def test_a_test_that_is_not_real_data_or_has_its_own_timeout_is_not_changed(markerNames: tuple[str, ...]) -> None:
    # ARRANGE
    config = _config(hasTimeoutPlugin=True)
    item = _item(*markerNames)

    # ACT
    exempt_real_data_from_timeout(config, [item])

    # ASSERT
    assert item.added == []


def test_a_real_data_test_is_not_marked_without_the_plugin() -> None:
    # ARRANGE
    config = _config(hasTimeoutPlugin=False)
    item = _item("real_data")

    # ACT
    exempt_real_data_from_timeout(config, [item])

    # ASSERT
    assert item.added == []
