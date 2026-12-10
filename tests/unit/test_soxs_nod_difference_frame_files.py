"""*the nod and offset difference frames are written so that fitsverify passes them (DY-2080)*"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData

from soxspipe.recipes.soxs_nod import soxs_nod

pytestmark = pytest.mark.unit

LONG_ORIGFILE = "raw_" + "long_raw_frame_name_" * 4 + ".fits"


def _frame(value: float) -> CCDData:
    frame = CCDData(np.full((4, 4), value, dtype="float32"), unit=u.electron)
    frame.header["ORIGFILE"] = LONG_ORIGFILE
    return frame


def _recipe(tmp_path: Path, recipeName: str) -> soxs_nod:
    recipe = soxs_nod.__new__(soxs_nod)
    recipe.log = SimpleNamespace(print=lambda *args, **kwargs: None)
    recipe.recipeName = recipeName
    recipe.sofName = "OBJECT_VIS"
    recipe.productDir = str(tmp_path)
    return recipe


def test_the_nod_difference_frames_carry_the_longstrn_card_and_their_data(tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(tmp_path, "soxs-nod")

    # ACT
    recipe._write_cycle_difference_frames(_frame(1.0), _frame(-1.0), 1, False)

    # ASSERT
    for name, value in (("OBJECT_VIS_AB_1.fits", 1.0), ("OBJECT_VIS_BA_1.fits", -1.0)):
        with fits.open(tmp_path / name, checksum=True) as hdus:
            assert hdus[0].header["ORIGFILE"] == LONG_ORIGFILE
            assert hdus[0].header["LONGSTRN"] == "OGIP 1.0"
            assert hdus[0].data[0, 0] == value


def test_the_offset_difference_frame_carries_the_longstrn_card(tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(tmp_path, "soxs-offset")

    # ACT
    recipe._write_cycle_difference_frames(_frame(2.0), False, 1, False)

    # ASSERT
    assert fits.getheader(tmp_path / "OBJECT_VIS_ONOFF_1.fits", 0)["LONGSTRN"] == "OGIP 1.0"
