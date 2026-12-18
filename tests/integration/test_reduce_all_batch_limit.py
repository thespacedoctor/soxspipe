"""`reduce all -b <n> -m` stops after `n` recipes have run, and a skipped SOF does not count (DY-2793)."""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pytest
from astropy.io import fits

from tests.integration.test_reduce_all_interrupted_recipe import (
    _Observed,
    _reducer,
    _settings,
    _start_run,
    _stored,
    _write_product,
    workspace,  # noqa: F401
)
from tests.integration.test_reduce_all_skip_counts import (
    _add_sof,
    _leave_error_log,
    _leave_product,
    _messages,
    _sof_name,
    observed,  # noqa: F401
)

pytestmark = pytest.mark.integration

SERIAL_AND_MULTIPROCESS = pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])


def _limit_messages(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "print" and "Batch limit" in message]


def _passed(workspacePath: Path, sofNames: list[str]) -> list[str]:
    return [sofName for sofName in sofNames if _stored(workspacePath, sofName)[0] == "pass"]


@SERIAL_AND_MULTIPROCESS
def test_the_batch_limit_stops_the_run_inside_one_recipe_type(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
    multiprocess: bool,
) -> None:
    sofNames = [_sof_name(minute) for minute in range(5)]
    for sofName in sofNames:
        _add_sof(workspace, sofName)

    _reducer(log, workspace).reduce(batch=2, multiprocess=multiprocess)

    assert len(observed.overwrites) == 2
    assert _passed(workspace, sofNames) == sofNames[:2]
    assert _limit_messages(log) == ["Batch limit of 2 reached, pausing reductions."]
    # THE SOFS PAST THE LIMIT ARE AS THEY WERE
    assert [_stored(workspace, sofName) for sofName in sofNames[2:]] == [(None, None)] * 3


@SERIAL_AND_MULTIPROCESS
def test_the_batch_limit_spans_two_recipe_types(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
    multiprocess: bool,
) -> None:
    flats = [_sof_name(minute) for minute in range(2)]
    stares = [_sof_name(minute, "STARE") for minute in range(2, 5)]
    for sofName in flats:
        _add_sof(workspace, sofName)
    for sofName in stares:
        _add_sof(workspace, sofName, "stare_obj", 2)
    collection = _reducer(log, workspace)
    collection.recipeList = ["mflat", "stare_obj"]

    collection.reduce(batch=3, multiprocess=multiprocess)

    assert len(observed.overwrites) == 3
    assert _passed(workspace, [*flats, *stares]) == [*flats, stares[0]]
    assert len(_limit_messages(log)) == 1


@SERIAL_AND_MULTIPROCESS
def test_skipped_sofs_ahead_of_new_ones_do_not_use_up_the_batch(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
    multiprocess: bool,
) -> None:
    # ARRANGE: FOUR SKIPPED SOFS, THEN THREE THAT STILL NEED TO RUN
    skipped = [_sof_name(minute) for minute in range(4)]
    newSofs = [_sof_name(minute) for minute in range(4, 7)]
    for sofName in [*skipped, *newSofs]:
        _add_sof(workspace, sofName)
    for sofName in skipped[:3]:
        _leave_product(log, workspace, sofName)
    _leave_error_log(log, workspace, skipped[3])

    # ACT
    _reducer(log, workspace).reduce(batch=2, multiprocess=multiprocess)

    # ASSERT
    assert len(observed.overwrites) == 2
    assert _passed(workspace, [*skipped, *newSofs]) == newSofs[:2]
    assert [message.split(":")[0] for message in _messages(log, "print")] == [
        "Skipped 3 mflat SOFs",
        "Skipped 1 mflat SOF",
    ]


def test_a_product_that_was_cut_short_is_not_a_refusal(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
) -> None:
    # ARRANGE: THE RECIPE REPLACES AN INCOMPLETE FITS FILE, SO THESE SOFS RUN AND COUNT
    for minute in range(3):
        _add_sof(workspace, _sof_name(minute))
        _leave_product(log, workspace, _sof_name(minute))
    for productPath in (workspace / "reduced").rglob("*.fits"):
        productPath.write_bytes(productPath.read_bytes()[:100])

    # ACT
    _reducer(log, workspace).reduce(batch=2, multiprocess=True)

    # ASSERT
    assert len(observed.overwrites) == 2


def test_failed_recipes_count_towards_the_batch_limit_in_a_multiprocess_run(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
) -> None:
    observed.qcFlag = "fail"
    for minute in range(3):
        _add_sof(workspace, _sof_name(minute))

    _reducer(log, workspace).reduce(batch=2, multiprocess=True)

    assert len(observed.overwrites) == 2


@pytest.mark.parametrize("isOverwrite", [False, True], ids=["interrupted", "overwrite"])
def test_a_sof_that_is_rebuilt_over_its_product_counts_towards_the_batch_limit(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
    isOverwrite: bool,
) -> None:
    # ARRANGE: EVERY SOF HAS A PRODUCT, WHICH THIS RUN REBUILDS
    sofNames = [_sof_name(minute) for minute in range(3)]
    for sofName in sofNames:
        _add_sof(workspace, sofName)
        if isOverwrite:
            _leave_product(log, workspace, sofName)
        else:
            interrupted = _start_run(log, workspace, overwrite=False, sofName=sofName)
            _write_product(interrupted, "from the interrupted run")
            interrupted.conn.close()
    collection = _reducer(log, workspace)
    collection.overwrite = isOverwrite

    # ACT
    collection.reduce(batch=2, multiprocess=True)

    # ASSERT
    assert observed.overwrites == [True, True]
    assert _passed(workspace, sofNames) == sofNames[:2]
    rebuilds = [message for level, message in log.messages if level == "print" and "being rebuilt" in message]
    assert len(rebuilds) == (0 if isOverwrite else 2)


def test_a_multiprocess_run_with_no_batch_limit_runs_every_sof(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,  # noqa: F811
) -> None:
    for minute in range(4):
        _add_sof(workspace, _sof_name(minute))

    _reducer(log, workspace).reduce(multiprocess=True)

    assert len(observed.overwrites) == 4
    assert _limit_messages(log) == []


@pytest.mark.parametrize("hasErrorLog", [False, True], ids=["product", "error-log"])
@pytest.mark.parametrize("isStareMode", [False, True], ids=["nod-mode", "stare-mode"])
@pytest.mark.parametrize(
    ("recipe", "sofLabel"),
    [
        ("mbias", "MBIAS"),
        ("mdark", "MDARK"),
        ("disp_solution", "DSOL"),
        ("order_centres", "OLOC"),
        ("mflat", "MFLAT"),
        ("spat_solution", "SSOL"),
        ("nod_std", "NOD_STD"),
        ("stare_std", "STARE_STD"),
        ("nod_obj", "NOD"),
        ("stare_obj", "STARE"),
        ("offset_obj", "OFFSET"),
        ("join", "JOIN"),
    ],
)
def test_the_product_path_the_limit_looks_at_is_the_one_the_recipe_refuses_over(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipe: str,
    sofLabel: str,
    isStareMode: bool,
    hasErrorLog: bool,
) -> None:
    """Build each real recipe over a product or an error log at the predicted path: it must refuse to run."""
    from soxspipe.commonutils.skipped_sofs import is_refused, predicted_product_path
    from soxspipe.recipes.base_recipe import RecipePreviouslyFailedError, RecipeProductExistsError

    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    settings = {
        **_settings(tmp_path),
        "soxs-nod": {"reduce-as-stare": isStareMode},
        "soxs-nod-std": {"reduce-as-stare": isStareMode},
    }
    sofPath = f"{tmp_path}/sessions/base/sof/{_sof_name(0, sofLabel)}"
    productPath = Path(predicted_product_path(recipe, sofPath, settings))
    productPath.parent.mkdir(parents=True)
    assert not is_refused(recipe, sofPath, settings)
    if hasErrorLog:
        productPath.with_name(f"{productPath.stem}_ERROR.log").write_text("it broke")
    else:
        fits.PrimaryHDU().writeto(productPath)

    # ACT AND ASSERT
    assert is_refused(recipe, sofPath, settings)
    with pytest.raises(RecipeProductExistsError) as refusal:
        reducerModule.run_recipe(log, recipe.replace("_obj", ""), sofPath, settings, overwrite=False)
    assert isinstance(refusal.value, RecipePreviouslyFailedError) is hasErrorLog
