#!/usr/bin/env python
"""
*The file suffix and the product labels of the merged spectrum*

This module imports nothing from the package, so any module can import it without a cycle.

Author
: David Young

Date Created
: November 24, 2026
"""

# THE SUFFIX OF THE MERGED SPECTRUM, `<SOF stem>_SPECTRUM.fits` (DY-2346)
SPECTRUM_SUFFIX = "_SPECTRUM"
# THE PRODUCT LABELS OF THE MERGED SPECTRUM TABLE AND OF ITS ASCII VERSION
SPECTRUM_TABLE_LABEL = "SPECTRUM_TABLE"
SPECTRUM_ASCII_LABEL = "SPECTRUM_ASCII"

# THE STEM THAT MARKS A PHASE 3 PRODUCT, AND THE SUFFIX A FAILED PRODUCT AND ITS ANCILLARY FILES ARE RENAMED WITH
PHASE3_STEM_SUFFIX = "_ph3"
FAILED_SUFFIX = "_FAILED"

# THE KIND TAGS OF THE RECTIFIED 2D SPECTRUM, ADDED TO THE `_ph3` STEM OF ITS PRODUCT (DY-2366)
RECTIFIED_2D_SUFFIX = "_2D"
RECTIFIED_2D_NOSKYSUB_SUFFIX = "_2D_NOSKYSUB"
# THE PRODUCT LABELS OF THE TWO FILES IN THE PRODUCTS TABLE, AND THE START OF THEIR `PRO CATG` (DY-2367)
RECTIFIED_2D_LABEL = "SPECTRUM_2D"
RECTIFIED_2D_NOSKYSUB_LABEL = "SPECTRUM_2D_NOSKYSUB"
RECTIFIED_2D_CATEGORY = "SCI_SLIT_FLUX_2D"
RECTIFIED_2D_NOSKYSUB_CATEGORY = "SCI_SLIT_FLUX_2D_NOSKYSUB"

# THE KIND TAG OF THE PNG PREVIEW, ADDED TO THE `_ph3` STEM OF ITS PRODUCT (DY-2363)
PREVIEW_SUFFIX = "_preview"


def rectified_2d_file_name(ph3Stem: str, isSkySubtracted: bool = True) -> str:
    """*the file name of the rectified 2D spectrum that goes with a Phase 3 product*

    **Key Arguments:**

    - ``ph3Stem`` -- the file name of the Phase 3 product without ``.fits``, ending in ``_ph3``
    - ``isSkySubtracted`` -- *True* for the sky-subtracted spectrum, *False* for the stare spectrum before sky
      subtraction. Default *True*

    **Return:**

    - ``fileName`` -- ``<ph3Stem>_2D.fits`` or ``<ph3Stem>_2D_NOSKYSUB.fits``

    **Usage:**

    ```python
    from soxspipe.commonutils.spectrum_names import rectified_2d_file_name
    fileName = rectified_2d_file_name("SOXS_20260112T012345_STARE_ph3", isSkySubtracted=False)
    ```
    """
    suffix = RECTIFIED_2D_SUFFIX if isSkySubtracted else RECTIFIED_2D_NOSKYSUB_SUFFIX
    return f"{ph3Stem}{suffix}.fits"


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
