"""The shipped NIR extraction recipes of both instruments carry a valid sky-tuning block (DY-1968, DY-2682)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.nir_sky_refit import DEFAULT_SETTINGS, read_sky_tuning_settings, sky_tuning_settings
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

OWN_CORRECTION_ORDERS = [10, 11, 12]
EXTRACTION_RECIPES = ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset", "soxs-offset-std"]
# THE X-SHOOTER NIR ORDERS (SPECTRAL_FORMAT_TAB_NIR.fits)
XSH_NIR_ORDERS = range(11, 27)
# THE X-SHOOTER NIR BLOCK, DERIVED FROM X-SHOOTER NIR STARES BY THE SOXS CRITERIA (DY-2682)
XSH_SKY_TUNING = {**DEFAULT_SETTINGS, "own-correction-orders": [], "own-tilt-min-order": 12}


def _blocks(node) -> list:
    """*every ``sky-tuning`` block nested anywhere in a settings tree*"""
    if not isinstance(node, dict):
        return []
    blocks = [node["sky-tuning"]] if "sky-tuning" in node else []
    for value in node.values():
        blocks.extend(_blocks(value))
    return blocks


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_every_soxs_nir_extraction_recipe_ships_the_default_sky_tuning_block(recipe):
    # ARRANGE
    nirSettings = shipped_settings("soxs_default_settings.yaml")[recipe]["nir"]

    # ACT
    block = nirSettings["sky-tuning"]

    # ASSERT
    assert block == DEFAULT_SETTINGS
    assert read_sky_tuning_settings(block).globalFit is True


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_every_soxs_nir_extraction_recipe_keeps_orders_10_to_12_on_their_own_pixel_correction(recipe):
    # ARRANGE
    block = shipped_settings("soxs_default_settings.yaml")[recipe]["nir"]["sky-tuning"]

    # ACT
    ownCorrectionOrders = block["own-correction-orders"]

    # ASSERT
    assert ownCorrectionOrders == OWN_CORRECTION_ORDERS


def test_the_code_default_keeps_orders_10_to_12_on_their_own_pixel_correction():
    # ACT
    settings = read_sky_tuning_settings(None)

    # ASSERT
    assert DEFAULT_SETTINGS["own-correction-orders"] == OWN_CORRECTION_ORDERS
    assert settings.ownCorrectionOrders == tuple(OWN_CORRECTION_ORDERS)
    assert sky_tuning_settings().ownCorrectionOrders == tuple(OWN_CORRECTION_ORDERS)


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_no_soxs_vis_arm_carries_a_sky_tuning_block(recipe):
    # ARRANGE
    settings = shipped_settings("soxs_default_settings.yaml")[recipe]

    # ACT
    blocks = _blocks(settings["vis"])

    # ASSERT
    assert blocks == []


def test_the_soxs_default_settings_carry_exactly_one_block_per_extraction_recipe():
    # ACT
    blocks = _blocks(shipped_settings("soxs_default_settings.yaml"))

    # ASSERT
    assert len(blocks) == len(EXTRACTION_RECIPES)


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_every_xshooter_nir_extraction_recipe_ships_the_xshooter_sky_tuning_block(recipe) -> None:
    # ARRANGE
    nirSettings = shipped_settings("xsh_default_settings.yaml")[recipe]["nir"]

    # ACT
    block = nirSettings["sky-tuning"]

    # ASSERT
    assert block == XSH_SKY_TUNING
    assert read_sky_tuning_settings(block).globalFit is True


def test_the_xshooter_own_correction_orders_are_xshooter_nir_orders() -> None:
    # ACT
    orders = set(XSH_SKY_TUNING["own-correction-orders"]) | ({XSH_SKY_TUNING["own-tilt-min-order"]} - {None})

    # ASSERT
    assert orders <= set(XSH_NIR_ORDERS)


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
@pytest.mark.parametrize("arm", ["uvb", "vis"])
def test_no_xshooter_uvb_or_vis_arm_carries_a_sky_tuning_block(recipe, arm) -> None:
    # ACT
    blocks = _blocks(shipped_settings("xsh_default_settings.yaml")[recipe][arm])

    # ASSERT
    assert blocks == []


def test_the_xshooter_unit_test_settings_carry_no_sky_tuning_block() -> None:
    # ACT
    blocks = _blocks(shipped_settings("test_settings_xsh.yaml"))

    # ASSERT
    assert blocks == []
