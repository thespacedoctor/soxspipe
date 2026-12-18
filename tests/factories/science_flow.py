"""Doubles that drive ``produce_product`` of the nod and offset recipes with every collaborator replaced (DY-2367)."""

from __future__ import annotations

from importlib import import_module
from types import SimpleNamespace
from typing import Any

import pytest

from soxspipe.recipes import soxs_nod, soxs_offset
from tests.factories.bare_recipes import bare_recipe

JOINS = {"10-11": 11}


def order_spy(recipe: Any, monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> list[Any]:
    """Record every call of the shift, and of the ASCII writer, in the order the recipe makes them."""
    shifted: list[Any] = []

    def shift(spectrumPath: Any = None) -> None:
        calls.append("barycentre")
        shifted.append(spectrumPath)

    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", shift)
    written = recipe._write_ascii_spectrum

    def ascii_spectrum(*args: Any, **kwargs: Any) -> Any:
        calls.append("ascii")
        return written(*args, **kwargs)

    monkeypatch.setattr(recipe, "_write_ascii_spectrum", ascii_spectrum)
    return shifted


def _stub_methods(recipe: Any, monkeypatch: pytest.MonkeyPatch, answers: dict[str, Any]) -> None:
    """Replace each method named in ``answers`` with a function that returns the answer."""
    for name, answer in answers.items():
        monkeypatch.setattr(recipe, name, lambda *args, _answer=answer, **kwargs: _answer)


def _stub_toolkit_quicklook(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(import_module("soxspipe.commonutils.toolkit"), "quicklook_image", lambda **kwargs: None)


def nod_flow_recipe(log: Any, monkeypatch: pytest.MonkeyPatch, rectified: Any) -> soxs_nod:
    """Return a nod recipe whose ``produce_product`` runs the stacked pass with every step stubbed.

    The stacked pass hands back ``rectified``, the merged 2D counts that ``produce_product`` writes at the end.
    """
    recipe = bare_recipe(soxs_nod, log, arm="VIS", kw=lambda keyword: keyword)
    frame = SimpleNamespace(header={})
    _stub_methods(
        recipe,
        monkeypatch,
        {
            "_read_nod_object_frames": ([frame], ["a.fits"]),
            "_build_on_target_frames": None,
            "_read_nod_calibration_inputs": (False, "order.fits", False),
            "_split_ab_frames": ([frame], [frame], [0.0], [0.0], ["a.fits"], ["b.fits"]),
            "_check_ab_balance": None,
            "_should_align_and_stack": True,
            "_copy_frames_for_cycle_pass": (),
            "_delete_stale_cycle_qc_rows": None,
            "_align_ab_frames": ([frame], [frame], None, None),
            "_reduce_stacked_ab_pair": import_module("soxspipe.recipes.soxs_nod").StackedAbPair(
                "STACK", JOINS, False, rectified
            ),
            "_barycentre_science_spectrum": None,
            "_write_ascii_spectrum": None,
            "_write_rectified_2d_products": None,
            "_report_unwritten_2d": None,
            "_plot_nod_stacked_spectrum_qcs": None,
            "report_output": "qc",
            "clean_up": None,
        },
    )
    _stub_toolkit_quicklook(monkeypatch)
    return recipe


def offset_flow_recipe(log: Any, monkeypatch: pytest.MonkeyPatch, rectified: Any) -> soxs_offset:
    """Return an offset recipe whose ``produce_product`` runs the stacked pass with every step stubbed.

    The stacked pass hands back ``rectified``, the merged 2D counts that ``produce_product`` writes at the end.
    """
    recipe = bare_recipe(soxs_offset, log, arm="VIS", kw=lambda keyword: keyword, onTargetCandidates=())
    frame = SimpleNamespace(header={})
    offsetModule = import_module("soxspipe.recipes.soxs_offset")
    monkeypatch.setattr(
        offsetModule, "classify_offset_frames", lambda *args: ([frame], [frame], ["on.fits"], ["off.fits"])
    )
    monkeypatch.setattr(offsetModule, "frames_named", lambda *args: ())
    _stub_methods(
        recipe,
        monkeypatch,
        {
            "_read_offset_object_frames": ([frame], ["on.fits"]),
            "_build_on_target_frames": None,
            "_read_calibration_inputs": (False, "order.fits", False),
            "_should_align_and_stack": True,
            "_copy_frames_for_cycle_pass": (),
            "_delete_stale_cycle_qc_rows": None,
            "_align_on_frames": [frame],
            "_reduce_stacked_offset_pair": import_module("soxspipe.recipes.soxs_offset").StackedOffsetPair(
                "STACK", "spectrum.fits", JOINS, False, rectified
            ),
            "_barycentre_science_spectrum": None,
            "_write_ascii_spectrum": None,
            "_write_rectified_2d_products": None,
            "_report_unwritten_2d": None,
            "_plot_stacked_spectrum_qcs": None,
            "report_output": "qc",
            "clean_up": None,
        },
    )
    _stub_toolkit_quicklook(monkeypatch)
    return recipe


def written_by(recipe: Any, monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> None:
    """Record the 2D write in ``calls`` with the merged counts it was given."""
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append(f"write_2d:{merged}"))
