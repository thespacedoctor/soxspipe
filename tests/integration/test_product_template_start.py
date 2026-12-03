"""The ``_ph3`` file-name stamp is the ``TPL START`` of the earliest on-target frame by ``MJD-OBS`` (DY-2593).

The stamp read ``ESO TPL START`` from the merged-spectrum header, which was the header of the first frame read from the
SOF. These tests list the SOF out of time order, put two templates in it, and reject the earliest frame, so the first
frame read and the earliest frame are different frames. The stare, nod and offset recipes follow one rule (Dave,
2026-12-03). A frame that the classifier puts on target counts even if it is rejected afterwards, so a re-reduction
keeps the name.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.on_target_frames import frames_named
from tests.factories import response_product_fits, synthetic_ccd
from tests.integration.test_nod_offset_on_target_frames import (
    _list_at_each_stack,
    _with_arcfiles,
    _without_trace,
)
from tests.integration.test_observing_recipe_orchestration import _route
from tests.integration.test_soxs_nod_reduction_characterization import (
    SINGLE_PAIR,
    _nod_header,
    _nod_recipe,
)
from tests.integration.test_soxs_nod_reduction_characterization import _patch as _patch_nod
from tests.integration.test_soxs_offset_reduction_characterization import (
    _offset_headers,
    _offset_recipe,
)
from tests.integration.test_soxs_offset_reduction_characterization import _patch as _patch_offset
from tests.integration.test_soxs_stare_reduction_characterization import _patch_stare
from tests.integration.test_stare_on_target_frames import EXPOSURE_SECONDS, _listed_stare

pytestmark = pytest.mark.integration

TPL_CARD = "ESO TPL START"
EARLY_TEMPLATE = "2026-01-02T03:00:00"
LATE_TEMPLATE = "2026-01-02T05:00:00"


def _template_starts(entries: Any) -> set[str | None]:
    """Return the product template starts that the on-target list handed to a stack carries."""
    return {entry.productTplStart for entry in entries}


def _nod_pair_out_of_time_order() -> list[dict[str, object]]:
    """Return an A and a B frame whose SOF lists the later template first and the earlier frame second."""
    return _with_arcfiles(
        [
            _nod_header(3.0, 60000.5, **{TPL_CARD: LATE_TEMPLATE}),
            _nod_header(-3.0, 60000.1, **{TPL_CARD: EARLY_TEMPLATE}),
        ]
    )


# NOD


def test_a_nod_sof_listed_out_of_time_order_is_stamped_with_the_earliest_frames_template_start(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE FIRST FRAME READ FROM THE SOF IS THE LATER TEMPLATE
    recipe, _ = _nod_recipe(log, tmp_path, _nod_pair_out_of_time_order())
    _patch_nod(recipe, monkeypatch, tmp_path)
    seen = _list_at_each_stack(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT: THE MASTER HEADER STAYS THE FIRST FRAME'S, AND ONLY THE STAMP FOLLOWS THE EARLIEST FRAME
    assert recipe.masterHeaderFrame.header[TPL_CARD] == LATE_TEMPLATE
    assert _template_starts(seen[0]) == {EARLY_TEMPLATE}


def test_a_nod_sof_in_time_order_keeps_the_template_start_of_its_first_frame(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    headers = [{**header, TPL_CARD: EARLY_TEMPLATE} for header in _with_arcfiles(SINGLE_PAIR)]
    recipe, _ = _nod_recipe(log, tmp_path, headers)
    _patch_nod(recipe, monkeypatch, tmp_path)
    seen = _list_at_each_stack(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert _template_starts(seen[0]) == {EARLY_TEMPLATE}


def test_a_nod_sof_whose_earliest_frame_is_rejected_keeps_its_template_start(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE B FRAME IS THE EARLIEST FRAME, AND ITS POSITION FINDS NO OBJECT TRACE
    recipe, _ = _nod_recipe(log, tmp_path, _nod_pair_out_of_time_order())
    _patch_nod(recipe, monkeypatch, tmp_path)
    _without_trace(recipe, monkeypatch, {(1, "B")})
    seen = _list_at_each_stack(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT: ONLY THE LATE FRAME IS LEFT IN THE LIST, AND IT CARRIES THE TEMPLATE START OF THE REJECTED ONE
    assert [entry.tplStart for entry in seen[0]] == [LATE_TEMPLATE]
    assert _template_starts(seen[0]) == {EARLY_TEMPLATE}


# OFFSET


def _two_offset_runs(onLateRun: float, onEarlyRun: float, offEarlyRun: float) -> list[dict[str, object]]:
    """Return two ON and OFF template runs, the later template listed first, with the given ``MJD-OBS`` times."""
    late = _offset_headers([(0.0, 0.0), (20.0, 20.0)], onLateRun, **{TPL_CARD: LATE_TEMPLATE})
    early = _offset_headers([(0.0, 0.0), (20.0, 20.0)], onEarlyRun, **{TPL_CARD: EARLY_TEMPLATE})
    early[1]["MJD-OBS"] = offEarlyRun
    return _with_arcfiles(late + early)


def test_an_offset_sof_listed_out_of_time_order_is_stamped_with_the_earliest_on_frames_template_start(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE FIRST FRAME READ FROM THE SOF IS THE LATER TEMPLATE
    recipe, _ = _offset_recipe(log, tmp_path, _two_offset_runs(60000.5, 60000.0, 60000.1))
    _patch_offset(recipe, monkeypatch, tmp_path)
    seen = _list_at_each_stack(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert recipe.masterHeaderFrame.header[TPL_CARD] == LATE_TEMPLATE
    assert _template_starts(seen[0]) == {EARLY_TEMPLATE}


def test_an_offset_off_frame_does_not_set_the_template_start_even_when_it_is_the_earliest_frame(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE EARLY TEMPLATE HAS THE EARLIEST FRAME OF THE SOF, AN OFF FRAME, BUT ITS ON FRAME IS THE LATEST
    recipe, _ = _offset_recipe(log, tmp_path, _two_offset_runs(60000.5, 60000.6, 60000.0))
    _patch_offset(recipe, monkeypatch, tmp_path)
    seen = _list_at_each_stack(recipe, monkeypatch)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert _template_starts(seen[0]) == {LATE_TEMPLATE}


def test_the_offset_cycle_pass_takes_its_on_frames_from_the_candidates_with_the_same_template_start(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: AN OFF FRAME IS THE EARLIEST FRAME OF THE SOF, AND THE CYCLE PASS TAKES ITS ON FRAMES FROM THE CANDIDATES
    recipe, _ = _offset_recipe(log, tmp_path, _two_offset_runs(60000.5, 60000.6, 60000.0))
    _patch_offset(recipe, monkeypatch, tmp_path)

    # ACT
    recipe.produce_product()

    # ASSERT: THE FILES OFFSET-0 AND OFFSET-2 ARE THE ON FRAMES
    onFrames = frames_named(recipe.onTargetCandidates, ["offset-0.fits", "offset-2.fits"])
    assert {entry.productTplStart for entry in onFrames} == {LATE_TEMPLATE}


# STARE


def _stare_flux_calibration_headers(recipe: Any, monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> list[Any]:
    """Run the stare recipe with a first frame of the later template and return the headers flux calibration got."""
    # THE DETRENDED STACK CARRIES THE HEADER OF THE FIRST FRAME READ FROM THE SOF
    detrended = synthetic_ccd(
        seed=511, prepared=True, headerOverrides={"EXPTIME": EXPOSURE_SECONDS, TPL_CARD: LATE_TEMPLATE}
    )
    _patch_stare(recipe, monkeypatch, tmpPath, detrended=detrended)
    headers: list[Any] = []

    class FakeFluxCalibrator:
        def __init__(self, **kwargs: Any) -> None:
            headers.append(kwargs["header"])

        def calibrate(self) -> tuple[str, pd.DataFrame]:
            return "fluxcal.fits", pd.DataFrame()

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "flux_calibration", FakeFluxCalibrator)
    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_stare"), "get_calibrations_path", lambda **_: "/cal")
    monkeypatch.setattr(
        import_module("soxspipe.recipes.soxs_stare"),
        "detector_lookup",
        lambda **_: type("Lookup", (), {"get": staticmethod(lambda arm: {"extinction": "extinction.dat"})})(),
    )
    monkeypatch.setattr(recipe, "_plot_merged_spectrum_qcs", lambda *_, **__: None)
    recipe.produce_product()
    return headers


def test_a_stare_sof_listed_out_of_time_order_is_stamped_with_the_earliest_frames_template_start(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE FIRST FRAME OF THE SOF IS THE LATER ONE
    routes = {_route(PRO_CATG="RESP_TAB_VIS"): [str(response_product_fits(tmp_path / "RESP_TAB_VIS.fits"))]}
    frameCards = [{"mjd": 61000.5, "tplStart": LATE_TEMPLATE}, {"mjd": 61000.1, "tplStart": EARLY_TEMPLATE}]
    recipe = _listed_stare(log, tmp_path, count=2, extraRoutes=routes, frameCards=frameCards)

    # ACT
    headers = _stare_flux_calibration_headers(recipe, monkeypatch, tmp_path)

    # ASSERT
    assert headers[0][TPL_CARD] == EARLY_TEMPLATE
    assert (headers[0]["PROV1"], headers[0]["PROV2"]) == ("SOXS.1", "SOXS.0")
