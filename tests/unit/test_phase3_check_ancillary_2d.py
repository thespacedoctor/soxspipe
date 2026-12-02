"""The rules for a linked 2D spectrum file, checked through the ``ASSON`` link of the Phase 3 product (DY-2374).

The 2D files are written by the real 2D writer, then one fault is put in. The product has the links ``soxs-join``
writes: ``ASSON2`` names the file, ``ASSOC2`` is ``ANCILLARY.2DSPECTRUM`` and ``ASSOM2`` is its md5 sum.
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.phase3_check import FAILURE, WARNING, check_phase3
from tests.factories.phase3_products import PRODUCT_NAME, finding_messages, phase3_spectrum_file, rewrite_product
from tests.factories.rectified_2d_files import rectified_2d_file

pytestmark = pytest.mark.unit

TWO_D_NAME = PRODUCT_NAME.replace("_ph3.fits", "_ph3_2D.fits")


def _findings(
    tmp_path: Path,
    log: object,
    change: Callable[[fits.HDUList], fits.HDUList | None] | None = None,
    *,
    fileName: str = TWO_D_NAME,
    **factoryArguments: object,
) -> list:
    """Write a product that links a 2D file, put a fault in the file with ``change``, and return the findings."""
    twoD = rectified_2d_file(tmp_path / TWO_D_NAME, **factoryArguments)
    if change is not None:
        rewrite_product(twoD, change)
    if fileName != TWO_D_NAME:
        twoD = twoD.rename(tmp_path / fileName)
    links = {
        "ASSON1": fileName,
        "ASSOC1": "ANCILLARY.2DSPECTRUM",
        "ASSOM1": hashlib.md5(twoD.read_bytes(), usedforsecurity=False).hexdigest(),
    }
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log, primary=links)
    return check_phase3(product)


def _failures(tmp_path: Path, log: object, change=None, **kwargs: object) -> list[str]:
    return finding_messages(_findings(tmp_path, log, change, **kwargs), FAILURE)


def _mentions(messages: list[str], *words: str) -> bool:
    return any("ASSON1" in message and all(word in message for word in words) for message in messages)


def test_a_good_2d_file_is_not_a_finding(tmp_path: Path, log: object) -> None:
    # ACT
    findings = _findings(tmp_path, log)

    # ASSERT
    assert findings == []


def test_a_2d_file_with_data_in_the_primary_hdu_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def add_data(hdus: fits.HDUList) -> None:
        hdus[0].data = np.zeros((2, 2))

    # ACT
    failures = _failures(tmp_path, log, add_data)

    # ASSERT
    assert _mentions(failures, "primary", "data")


def test_a_2d_file_without_the_qual_image_is_a_failure(tmp_path: Path, log: object) -> None:
    # ACT
    failures = _failures(tmp_path, log, lambda hdus: fits.HDUList(list(hdus)[:3]))

    # ASSERT
    assert _mentions(failures, "FLUX", "ERR", "QUAL")


def test_a_2d_file_with_the_images_in_another_order_is_a_failure(tmp_path: Path, log: object) -> None:
    # ACT
    failures = _failures(tmp_path, log, lambda hdus: fits.HDUList([hdus[0], hdus[2], hdus[1], hdus[3]]))

    # ASSERT
    assert _mentions(failures, "FLUX", "ERR", "QUAL")


def test_a_2d_file_whose_images_differ_in_shape_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def crop_err(hdus: fits.HDUList) -> None:
        hdus["ERR"].data = hdus["ERR"].data[:, :-1]

    # ACT
    failures = _failures(tmp_path, log, crop_err)

    # ASSERT
    assert _mentions(failures, "shape")


@pytest.mark.parametrize("extension", ["FLUX", "ERR"])
def test_a_nan_in_the_flux_or_err_image_is_a_failure(tmp_path: Path, log: object, extension: str) -> None:
    # ARRANGE
    def add_nan(hdus: fits.HDUList) -> None:
        hdus[extension].data[2, 3] = np.nan

    # ACT
    failures = _failures(tmp_path, log, add_nan)

    # ASSERT
    assert _mentions(failures, extension, "NaN")


def test_a_negative_err_value_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def make_negative(hdus: fits.HDUList) -> None:
        hdus["ERR"].data[2, 3] = -1.0

    # ACT
    failures = _failures(tmp_path, log, make_negative)

    # ASSERT
    assert _mentions(failures, "ERR", "negative")


def test_a_qual_value_with_a_bit_that_is_not_defined_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def add_bit(hdus: fits.HDUList) -> None:
        hdus["QUAL"].data[2, 3] = 16

    # ACT
    failures = _failures(tmp_path, log, add_bit)

    # ASSERT
    assert _mentions(failures, "QUAL", "bit")


def test_a_qual_image_that_is_not_integer_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def make_float(hdus: fits.HDUList) -> None:
        hdus["QUAL"] = fits.ImageHDU(hdus["QUAL"].data.astype(float), header=hdus["QUAL"].header, name="QUAL")

    # ACT
    failures = _failures(tmp_path, log, make_float)

    # ASSERT
    assert _mentions(failures, "QUAL", "integer")


@pytest.mark.parametrize(
    ("keyword", "value", "expected"),
    [
        ("CTYPE1", "WAVE-LOG", "CTYPE1"),
        ("CUNIT1", "Angstrom", "CUNIT1"),
        ("CTYPE2", "POS", "CTYPE2"),
        ("CUNIT2", "deg", "CUNIT2"),
        ("CDELT1", -0.03, "CDELT1"),
        ("CRVAL1", 0.0, "CRVAL1"),
        ("CDELT2", 0.0, "CDELT2"),
    ],
)
def test_a_2d_wcs_card_that_is_not_the_air_log_wavelength_by_slit_axes_is_a_failure(
    tmp_path: Path, log: object, keyword: str, value: object, expected: str
) -> None:
    # ARRANGE
    def change_card(hdus: fits.HDUList) -> None:
        hdus["FLUX"].header[keyword] = value

    # ACT
    failures = _failures(tmp_path, log, change_card)

    # ASSERT
    assert _mentions(failures, "FLUX", expected)


def test_a_2d_image_with_a_wcs_that_differs_from_the_others_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def shift_reference(hdus: fits.HDUList) -> None:
        hdus["ERR"].header["CRVAL1"] = hdus["ERR"].header["CRVAL1"] * 1.001

    # ACT
    failures = _failures(tmp_path, log, shift_reference)

    # ASSERT
    assert _mentions(failures, "WCS", "differs")


@pytest.mark.parametrize("extension", ["FLUX", "ERR"])
def test_a_flux_or_err_image_with_no_bunit_is_a_failure(tmp_path: Path, log: object, extension: str) -> None:
    # ARRANGE
    def drop_unit(hdus: fits.HDUList) -> None:
        del hdus[extension].header["BUNIT"]

    # ACT
    failures = _failures(tmp_path, log, drop_unit)

    # ASSERT
    assert _mentions(failures, extension, "BUNIT")


def test_a_2d_file_whose_origfile_is_not_its_name_is_a_failure(tmp_path: Path, log: object) -> None:
    # ACT
    failures = _failures(tmp_path, log, lambda hdus: hdus[0].header.update({"ORIGFILE": "other.fits"}))

    # ASSERT
    assert _mentions(failures, "ORIGFILE", TWO_D_NAME)


def test_a_2d_file_renamed_failed_keeps_the_origfile_it_was_written_with(tmp_path: Path, log: object) -> None:
    # ARRANGE
    failedName = TWO_D_NAME.replace("_2D.fits", "_2D_FAILED.fits")

    # ACT
    findings = _findings(tmp_path, log, fileName=failedName)

    # ASSERT
    assert not _mentions(finding_messages(findings, FAILURE), "ORIGFILE")


def test_a_2d_file_renamed_failed_whose_origfile_has_the_failed_name_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    failedName = TWO_D_NAME.replace("_2D.fits", "_2D_FAILED.fits")

    # ACT
    failures = _failures(
        tmp_path, log, lambda hdus: hdus[0].header.update({"ORIGFILE": failedName}), fileName=failedName
    )

    # ASSERT
    assert _mentions(failures, "ORIGFILE", TWO_D_NAME)


def test_a_2d_file_with_another_flux_calibration_than_the_product_is_a_warning(tmp_path: Path, log: object) -> None:
    # ACT
    findings = _findings(tmp_path, log, isCalibrated=False)

    # ASSERT
    assert finding_messages(findings, FAILURE) == []
    assert any("ASSON1" in message and "FLUXCAL" in message for message in finding_messages(findings, WARNING))


def test_a_2d_file_with_another_wavelength_frame_than_the_product_is_a_warning(tmp_path: Path, log: object) -> None:
    # ACT
    findings = _findings(tmp_path, log, isBarycentric=False)

    # ASSERT
    assert finding_messages(findings, FAILURE) == []
    assert any("ASSON1" in message and "SPECSYS" in message for message in finding_messages(findings, WARNING))


def test_a_linked_fits_file_that_is_not_a_2d_spectrum_gets_no_2d_rules(tmp_path: Path, log: object) -> None:
    # ACT
    findings = _findings(tmp_path, log, lambda hdus: hdus[0].header.update({"PRODCATG": "ANCILLARY.OTHER"}))

    # ASSERT
    assert finding_messages(findings, FAILURE) == []
