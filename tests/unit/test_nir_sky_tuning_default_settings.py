"""The shipped SOXS NIR extraction recipes carry a valid sky-tuning block, and no other settings file does (DY-1968)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.nir_sky_refit import DEFAULT_SETTINGS, read_sky_tuning_settings, sky_tuning_settings
from tests.factories.shipped_settings import SHIPPED_DEFAULTS_FILES, shipped_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
OWN_CORRECTION_ORDERS = [10, 11, 12]
EXTRACTION_RECIPES = ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset", "soxs-offset-std"]


def _settings(fileName: str) -> dict:
    """The shipped defaults come from the cached loader. The tracked test settings file is parsed directly."""
    if fileName in SHIPPED_DEFAULTS_FILES:
        return shipped_settings(fileName)
    return yaml.safe_load((PACKAGE_DIR / fileName).read_text())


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
    nirSettings = _settings("soxs_default_settings.yaml")[recipe]["nir"]

    # ACT
    block = nirSettings["sky-tuning"]

    # ASSERT
    assert block == DEFAULT_SETTINGS
    assert read_sky_tuning_settings(block).globalFit is True


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_every_soxs_nir_extraction_recipe_keeps_orders_10_to_12_on_their_own_pixel_correction(recipe):
    # ARRANGE
    block = _settings("soxs_default_settings.yaml")[recipe]["nir"]["sky-tuning"]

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
    settings = _settings("soxs_default_settings.yaml")[recipe]

    # ACT
    blocks = _blocks(settings["vis"])

    # ASSERT
    assert blocks == []


def test_the_soxs_default_settings_carry_exactly_one_block_per_extraction_recipe():
    # ACT
    blocks = _blocks(_settings("soxs_default_settings.yaml"))

    # ASSERT
    assert len(blocks) == len(EXTRACTION_RECIPES)


@pytest.mark.parametrize("fileName", ["xsh_default_settings.yaml", "test_settings_xsh.yaml"])
def test_xshooter_settings_carry_no_sky_tuning_block(fileName):
    # ACT
    blocks = _blocks(_settings(fileName))

    # ASSERT
    assert blocks == []
