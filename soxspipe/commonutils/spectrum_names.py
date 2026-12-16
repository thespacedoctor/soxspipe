#!/usr/bin/env python
"""
*The file suffix and the product labels of the merged spectrum*

This module imports nothing from the package, so any module can import it without a cycle.

Author
: David Young

Date Created
: November 24, 2026
"""

import re
from datetime import datetime

# THE SUFFIX OF THE MERGED SPECTRUM, `<SOF stem>_SPECTRUM.fits` (DY-2346)
SPECTRUM_SUFFIX = "_SPECTRUM"
# THE PRODUCT LABELS OF THE MERGED SPECTRUM TABLE AND OF ITS ASCII VERSION
SPECTRUM_TABLE_LABEL = "SPECTRUM_TABLE"
SPECTRUM_ASCII_LABEL = "SPECTRUM_ASCII"

# THE STEM THAT MARKS A PHASE 3 PRODUCT, AND THE SUFFIX A FAILED PRODUCT AND ITS ANCILLARY FILES ARE RENAMED WITH
PHASE3_STEM_SUFFIX = "_ph3"
FAILED_SUFFIX = "_FAILED"
# THE `_ph3` STEM IN A FILE NAME: IT ENDS THE STEM OF THE PRODUCT, AND THE KIND TAG OF AN ANCILLARY FILE FOLLOWS IT
_PHASE3_STEM_PATTERN = re.compile(rf"{PHASE3_STEM_SUFFIX}(?=[_.]|$)")

# THE KIND TAGS OF THE RECTIFIED 2D SPECTRUM, ADDED TO THE `_ph3` STEM OF ITS PRODUCT (DY-2366)
RECTIFIED_2D_SUFFIX = "_2D"
RECTIFIED_2D_NOSKYSUB_SUFFIX = "_2D_NOSKYSUB"
# THE PRODUCT LABELS OF THE TWO FILES IN THE PRODUCTS TABLE, AND THE START OF THEIR `PRO CATG` (DY-2367)
RECTIFIED_2D_LABEL = "SPECTRUM_2D"
RECTIFIED_2D_NOSKYSUB_LABEL = "SPECTRUM_2D_NOSKYSUB"
RECTIFIED_2D_CATEGORY = "SCI_SLIT_FLUX_2D"
RECTIFIED_2D_NOSKYSUB_CATEGORY = "SCI_SLIT_FLUX_2D_NOSKYSUB"
# THE ARM FIELD THAT A JOINED PRODUCT ADDS TO THE NAME OF THE 2D FILE IT COPIES FROM EACH ARM, BY ARM (DY-2328, DY-2373)
ARM_FIELDS = {"VIS": "UVVIS", "NIR": "NIR"}

# THE FILE NAME OF A PHASE 3 PRODUCT: `SOXS_[<ARM>_]<`ESO TPL START` YYYYMMDDTHHMMSS>_<MODE>_ph3.fits` (DY-2298)
PHASE3_PRODUCT_PREFIX = "SOXS"
OBSERVING_MODES = ("STARE", "NOD", "OFFSET")
JOIN_SOF_MODE_PATTERN = re.compile(rf"_JOIN_({'|'.join(OBSERVING_MODES)})(?:_|$)")
# THE FORM OF THE TIME STAMP IN THE NAME OF A PRODUCT
STAMP_FORMAT = "%Y%m%dT%H%M%S"

# THE `PRODCATG` OF A PHASE 3 SPECTRUM, WHICH IS ALSO THE `ESO PRO CATG` OF ITS JOIN ROW IN `product_frames`
PRODUCT_CATEGORY = "SCIENCE.SPECTRUM"

# THE KIND TAG OF THE PNG PREVIEW, ADDED TO THE `_ph3` STEM OF ITS PRODUCT (DY-2363)
PREVIEW_SUFFIX = "_preview"


class Phase3NameError(ValueError):
    """*a product cannot be named, because the ``ESO TPL START`` of its arm is not a time*"""


def rectified_2d_file_name(ph3Stem: str, isSkySubtracted: bool = True, arm: str | None = None) -> str:
    """*the file name of the rectified 2D spectrum that goes with a Phase 3 product*

    **Key Arguments:**

    - ``ph3Stem`` -- the file name of the Phase 3 product without ``.fits``, ending in ``_ph3``
    - ``isSkySubtracted`` -- *True* for the sky-subtracted spectrum, *False* for the stare spectrum before sky
      subtraction. Default *True*
    - ``arm`` -- ``VIS`` or ``NIR`` (in any case), for a joined product that carries the 2D files of both arms. A
      single-arm product has the arm in its stem already. Default *None*

    **Return:**

    - ``fileName`` -- ``<ph3Stem>_2D.fits`` or ``<ph3Stem>_2D_NOSKYSUB.fits``, with ``_UVVIS`` (VIS) or ``_NIR``
      before the kind tag when ``arm`` is given

    **Raises:**

    - ``ValueError`` -- if ``arm`` is not ``VIS`` or ``NIR``

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import rectified_2d_file_name
    fileName = rectified_2d_file_name("SOXS_20260112T012345_STARE_ph3", isSkySubtracted=False)
    ```
    """
    suffix = RECTIFIED_2D_SUFFIX if isSkySubtracted else RECTIFIED_2D_NOSKYSUB_SUFFIX
    if arm and arm.upper() not in ARM_FIELDS:
        raise ValueError(f"The arm {arm!r} is not one of {', '.join(ARM_FIELDS)}, so the 2D file cannot be named.")
    armField = f"_{ARM_FIELDS[arm.upper()]}" if arm else ""
    return f"{ph3Stem}{armField}{suffix}.fits"


def rectified_2d_label(isSkySubtracted: bool = True) -> str:
    """*the product label of a rectified 2D spectrum in the products table*

    **Key Arguments:**

    - ``isSkySubtracted`` -- *True* for the sky-subtracted spectrum, *False* for the one before sky subtraction.
      Default *True*

    **Return:**

    - ``label`` -- ``SPECTRUM_2D`` or ``SPECTRUM_2D_NOSKYSUB``
    """
    return RECTIFIED_2D_LABEL if isSkySubtracted else RECTIFIED_2D_NOSKYSUB_LABEL


def rectified_2d_pro_catg(arm: str, isSkySubtracted: bool = True) -> str:
    """*the ``PRO CATG`` of a rectified 2D spectrum, which the sof map predicts for its product row*

    **Key Arguments:**

    - ``arm`` -- the arm of the spectrum, in any case
    - ``isSkySubtracted`` -- *True* for the sky-subtracted spectrum, *False* for the one before sky subtraction.
      Default *True*

    **Return:**

    - ``category`` -- ``SCI_SLIT_FLUX_2D_<ARM>`` or ``SCI_SLIT_FLUX_2D_NOSKYSUB_<ARM>``

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import rectified_2d_pro_catg
    category = rectified_2d_pro_catg("VIS", isSkySubtracted=False)
    ```
    """
    base = RECTIFIED_2D_CATEGORY if isSkySubtracted else RECTIFIED_2D_NOSKYSUB_CATEGORY
    return f"{base}_{arm}".upper()


def preview_file_name(ph3Stem: str) -> str:
    """*the file name of the PNG preview that goes with a Phase 3 product*

    **Key Arguments:**

    - ``ph3Stem`` -- the file name of the Phase 3 product without ``.fits``, ending in ``_ph3``

    **Return:**

    - ``fileName`` -- ``<ph3Stem>_preview.png``

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import preview_file_name
    fileName = preview_file_name("SOXS_20260112T012345_STARE_ph3")
    ```
    """
    return f"{ph3Stem}{PREVIEW_SUFFIX}.png"


def phase3_product_file_name(stamp: str, mode: str, arm: str | None = None) -> str:
    """*the file name of a Phase 3 product*

    **Key Arguments:**

    - ``stamp`` -- the ``ESO TPL START`` of the product as ``YYYYMMDDTHHMMSS`` (see ``template_start_stamp``)
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``
    - ``arm`` -- ``VIS`` or ``NIR`` for a single-arm product. Default *None*, for a joined product (no arm field)

    **Return:**

    - ``fileName`` -- ``SOXS_<stamp>_<mode>_ph3.fits``, or ``SOXS_<arm>_<stamp>_<mode>_ph3.fits``

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import phase3_product_file_name
    fileName = phase3_product_file_name("20260102T030405", "STARE", arm="VIS")
    ```
    """
    fields = [PHASE3_PRODUCT_PREFIX, *([arm] if arm else []), stamp, mode]
    return f"{'_'.join(fields)}{PHASE3_STEM_SUFFIX}.fits"


def template_start_stamp(templateStart: str) -> str:
    """*write the template start of a product, its ``ESO TPL START``, as ``YYYYMMDDTHHMMSS``*

    The fraction of a second is cut, not rounded.

    **Key Arguments:**

    - ``templateStart`` -- the ``ESO TPL START`` of the product, an ISO time such as ``2026-01-02T03:04:05``

    **Return:**

    - ``stamp`` -- the time stamp

    **Raises:**

    - ``Phase3NameError`` -- if ``templateStart`` is not an ISO time

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import template_start_stamp
    stamp = template_start_stamp("2026-01-02T03:04:05.678")
    # "20260102T030405"
    ```
    """
    try:
        return datetime.fromisoformat(str(templateStart)).strftime(STAMP_FORMAT)
    except ValueError as error:
        raise Phase3NameError(
            f"The ESO TPL START {templateStart!r} is not a time, so the product cannot be named."
        ) from error


def mode_from_join_sof_name(sofName: str) -> str:
    """*read the observing mode from the name of a ``soxs-join`` SOF*

    **Key Arguments:**

    - ``sofName`` -- the SOF file name or path, ``<stamp>_<arms>_JOIN_<mode>_<object>.sof``

    **Return:**

    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``

    **Raises:**

    - ``ValueError`` -- if the name holds no observing mode

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import mode_from_join_sof_name
    mode = mode_from_join_sof_name("20260102T030405_VISNIR_JOIN_STARE_SN2024ABC.sof")
    ```
    """
    match = JOIN_SOF_MODE_PATTERN.search(sofName.rsplit("/", 1)[-1])
    if match is None:
        raise ValueError(
            f"The SOF name {sofName!r} holds no observing mode ({', '.join(OBSERVING_MODES)}), "
            "so the Phase 3 product cannot be named."
        )
    return match.group(1)


def _require_bare_file_name(fileName: str) -> None:
    """*raise ``ValueError`` unless the name is a file name alone: no folder, no path separator, not ``.`` or ``..``*"""
    if not fileName or fileName in (".", "..") or any(separator in fileName for separator in ("/", "\\", "\0")):
        raise ValueError(f"The name {fileName!r} is not a bare file name, so it has no failed or original name.")


def failed_file_name(fileName: str) -> str:
    """*the name a file gets when its product fails the Phase 3 checker: ``_FAILED`` added after its ``_ph3`` stem*

    Every file of a failed product shares the stem ``<ph3 stem>_FAILED`` (Dave, 2026-12-02, DY-2374), so
    ``ancillary_file_names`` finds them under that stem.

    **Key Arguments:**

    - ``fileName`` -- the file name of a Phase 3 product or one of its ancillary files

    **Return:**

    - ``failedName`` -- the name with ``_FAILED`` after the ``_ph3`` stem: ``<ph3 stem>_FAILED.fits``,
      ``<ph3 stem>_FAILED_2D.fits`` and ``<ph3 stem>_FAILED_UVVIS_2D.fits``

    **Raises:**

    - ``ValueError`` -- if the name is not a bare file name (it has a folder or a path separator), has no ``_ph3``
      stem, or already has ``_FAILED`` after it

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import failed_file_name
    failedName = failed_file_name("SOXS_20260102T030405_STARE_ph3_2D.fits")
    ```
    """
    _require_bare_file_name(fileName)
    match = _PHASE3_STEM_PATTERN.search(fileName)
    if match is None or fileName[match.end() :].startswith(FAILED_SUFFIX):
        raise ValueError(
            f"The file name {fileName!r} has no {PHASE3_STEM_SUFFIX} stem that is not already {FAILED_SUFFIX}, "
            "so it cannot be given a failed name."
        )
    return f"{fileName[: match.end()]}{FAILED_SUFFIX}{fileName[match.end() :]}"


def original_file_name(fileName: str) -> str:
    """*the name a file had before ``failed_file_name`` renamed it, which is its ``ORIGFILE``*

    **Key Arguments:**

    - ``fileName`` -- the file name, which may have ``_FAILED`` after its ``_ph3`` stem

    **Return:**

    - ``originalName`` -- the name without the ``_FAILED`` that follows ``_ph3``, or ``fileName`` unchanged when it has
      none

    **Raises:**

    - ``ValueError`` -- if the name is not a bare file name (it has a folder or a path separator)

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import original_file_name
    originalName = original_file_name("SOXS_20260102T030405_STARE_ph3_FAILED_2D.fits")
    ```
    """
    _require_bare_file_name(fileName)
    match = _PHASE3_STEM_PATTERN.search(fileName)
    if match is None or not fileName[match.end() :].startswith(FAILED_SUFFIX):
        return fileName
    return f"{fileName[: match.end()]}{fileName[match.end() + len(FAILED_SUFFIX) :]}"


def _rectified_2d_file_names(ph3Stem: str) -> set[str]:
    """*every file name that a 2D spectrum of a Phase 3 product can have: either kind, with or without the arm*"""
    return {
        rectified_2d_file_name(ph3Stem, isSkySubtracted=isSkySubtracted, arm=arm)
        for arm in (None, *ARM_FIELDS)
        for isSkySubtracted in (True, False)
    }


def is_rectified_2d_file_name(fileName: str) -> bool:
    """*True when a file is named as a rectified 2D spectrum of a Phase 3 product*

    **Key Arguments:**

    - ``fileName`` -- the bare file name, which may have the ``_FAILED`` of a failed product

    **Return:**

    - ``isRectified2d`` -- *True* when ``rectified_2d_file_name`` gives this name for the ``_ph3`` stem in it

    **Raises:**

    - ``ValueError`` -- if the name is not a bare file name (it has a folder or a path separator)

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import is_rectified_2d_file_name
    is_rectified_2d_file_name("SOXS_20260102T030405_STARE_ph3_UVVIS_2D.fits")  # True
    ```
    """
    originalName = original_file_name(fileName)
    match = _PHASE3_STEM_PATTERN.search(originalName)
    return match is not None and originalName in _rectified_2d_file_names(originalName[: match.end()])


def ancillary_file_names(ph3Stem: str, names: list[str]) -> list[str]:
    """*pick the ancillary files of a Phase 3 product from a list of file names*

    An ancillary file takes the ``_ph3`` stem of its product and one known kind tag: the preview PNG, the rectified 2D
    spectrum, or the rectified 2D spectrum before sky subtraction. A joined product has the two 2D files of each arm,
    with the arm field before the kind tag. No other name is picked, even when it starts with the stem.

    **Key Arguments:**

    - ``ph3Stem`` -- the file name of the product without ``.fits``
    - ``names`` -- the file names to pick from, for example the content of the product folder

    **Return:**

    - ``ancillary`` -- the names that are one of the known ancillary files of the product, sorted

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import ancillary_file_names
    found = ancillary_file_names("SOXS_20260102T030405_STARE_ph3", os.listdir(productDir))
    ```
    """
    known = {preview_file_name(ph3Stem), *_rectified_2d_file_names(ph3Stem)}
    return sorted(name for name in names if name in known)
