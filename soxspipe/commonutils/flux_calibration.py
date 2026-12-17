#!/usr/bin/env python
"""
*Flux calibrate an extracted science spectrum using an instrument response function*

Author
: David Young

Date Created
: July 28, 2023
"""

from __future__ import annotations

import os
from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.background_flux import background_counts
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.qual_bits import QUAL_COLUMN, no_data_mask
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    BACKGROUND_COUNTS_COLUMN,
    ERR_COLUMN,
    FLUX_BOXCAR_COLUMN,
    FLUX_BOXCAR_COUNTS_COLUMN,
    FLUX_COLUMN,
    XSH_ERR_COLUMN,
    XSH_FLUX_COLUMN,
    error_counts,
    require_error_column,
)
from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX

if TYPE_CHECKING:
    import pandas as pd

    from soxspipe.commonutils.rectified_frame import RectifiedCalibration

os.environ["TERM"] = "vt100"

# THE COLUMN OF THE EXTRACTED SPECTRUM THE FLUX CALIBRATION CARRIES WHEN THE SPECTRUM HAS IT
OPTIONAL_SPECTRUM_COLUMNS = ("SKY_COUNTS",)


def _calculate_flux_calibration(
    counts: Any,
    exposureTime: float,
    responseFactors: Any,
    extinctionFactors: Any,
) -> Any:
    """Return calibrated flux values from the pipeline calibration factors."""
    return counts / exposureTime * extinctionFactors * responseFactors * 10**-17


def _require_spectrum_columns(spectrum: Any, isSoxs: bool) -> str:
    """Raise a ValueError that names the columns of the extracted spectrum the flux calibration needs and lacks.

    The spectrum needs the error column of its instrument, ``ERR_COUNTS`` for SOXS or ``VARIANCE`` for X-Shooter. A
    spectrum with the error column of the other layout is refused with an error that says so, not calibrated under
    the wrong names.

    **Return:**

    - ``errorName`` -- the name of the error column of the spectrum
    """
    errorName = require_error_column(spectrum.columns, isSoxs)
    needed = ("WAVE", "FLUX_COUNTS", errorName, "SNR")
    missing = [name for name in needed if name not in spectrum.columns]
    if missing:
        raise ValueError(
            f"The extracted spectrum is missing the column(s) {', '.join(missing)}, so it cannot be flux calibrated; "
            f"it needs {', '.join(needed)}."
        )
    return errorName


def _column_values(spectrum: Any, name: str, dtype: Any = None) -> Any:
    """Return a column as a plain array, with masked cells set to NaN.

    ``np.asarray`` on an astropy ``MaskedColumn`` returns the data under the mask, which holds fill values. A masked
    cell is missing data, so it becomes NaN in a floating-point column. Other columns are returned as they are.
    """
    import numpy as np

    column = spectrum[name]
    if np.ma.isMaskedArray(column):
        column = np.ma.asarray(column) if dtype is None else np.ma.asarray(column, dtype=dtype)
        if column.dtype.kind == "f":
            return column.filled(np.nan)
    return np.asarray(column, dtype=dtype)


def _flux_calibrated_columns(
    spectrum: Any,
    fluxCalibrated: Any,
    errorCalibrated: Any,
    isSoxs: bool,
    errorName: str,
    sideColumns: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Return the columns of the flux-calibrated table, in order.

    A SOXS spectrum gives ``FLUX`` and ``ERR``, then ``BGFLUX`` when ``sideColumns`` has it, then the counts and their
    error (``FLUX_COUNTS`` and ``ERR_COUNTS``), the sky and the SNR of the extracted spectrum unchanged, so the sky
    stays in electrons per pixel. Any other column of ``sideColumns`` (``FLUX_BOXCAR``, DY-1339) comes after every
    older column, followed by the ``FLUX_BOXCAR_COUNTS`` of the spectrum when it has them, so the older columns keep
    their places. ``BGFLUX_COUNTS`` (DY-2787), the sky in electrons that ``BGFLUX`` was made from, is the last column of
    all. An X-Shooter spectrum, which has ``VARIANCE`` in place of ``ERR_COUNTS``, keeps its older
    ``FLUX_CALIBRATED`` and ``ERR_CALIBRATED`` names and its ``VARIANCE``, and has no ``BGFLUX``. The instrument sets
    the names. ``SKY_COUNTS`` is carried only when the spectrum has it: the nod and offset recipes extract no sky
    model.
    """
    import numpy as np

    sideColumns = dict(sideColumns or {})
    backgroundCounts = sideColumns.pop(BACKGROUND_COUNTS_COLUMN, None)

    columns = {
        "WAVE": _column_values(spectrum, "WAVE", float),
        FLUX_COLUMN if isSoxs else XSH_FLUX_COLUMN: np.asarray(fluxCalibrated, dtype=float),
        ERR_COLUMN if isSoxs else XSH_ERR_COLUMN: np.asarray(errorCalibrated, dtype=float),
    }
    if BACKGROUND_COLUMN in sideColumns:
        columns[BACKGROUND_COLUMN] = np.asarray(sideColumns.pop(BACKGROUND_COLUMN), dtype=float)
    columns["FLUX_COUNTS"] = _column_values(spectrum, "FLUX_COUNTS")
    columns[errorName] = _column_values(spectrum, errorName)
    for name in OPTIONAL_SPECTRUM_COLUMNS:
        if name in spectrum.columns:
            columns[name] = _column_values(spectrum, name)
    columns["SNR"] = _column_values(spectrum, "SNR")
    if QUAL_COLUMN in spectrum.columns:
        columns[QUAL_COLUMN] = np.asarray(spectrum[QUAL_COLUMN], dtype=np.int32)
    for name, values in sideColumns.items():
        columns[name] = np.asarray(values, dtype=float)
    if FLUX_BOXCAR_COUNTS_COLUMN in spectrum.columns:
        columns[FLUX_BOXCAR_COUNTS_COLUMN] = _column_values(spectrum, FLUX_BOXCAR_COUNTS_COLUMN)
    if backgroundCounts is not None:
        columns[BACKGROUND_COUNTS_COLUMN] = np.asarray(backgroundCounts, dtype=float)
    return columns


def _calibrated_side_columns(
    spectrum: Any, qc: Any, isSoxs: bool, binning: int, calibrateCounts: Any, isNoData: Any
) -> dict[str, Any]:
    """Return the optional columns of the calibrated table, each passed through the factors of the flux.

    ``BGFLUX`` is the sky summed over the extraction aperture, which only a SOXS stare spectrum has (see
    ``background_counts``). ``BGFLUX_COUNTS`` (DY-2787) is the same sum in electrons, kept as it is: it is not divided
    by the binning and not calibrated, so it is on the basis of ``FLUX_COUNTS``. It exists exactly when ``BGFLUX`` does.
    ``FLUX_BOXCAR`` is the robust boxcar counts (DY-1339), which a spectrum from before DY-1339 and an X-Shooter
    spectrum lack. A column the spectrum cannot give is left out. A bin with no data keeps 0 whatever the factors are.
    """
    import numpy as np

    background = background_counts(spectrum, qc) if isSoxs else None
    calibrated = {
        BACKGROUND_COLUMN: None if background is None else calibrateCounts(background / binning),
        FLUX_BOXCAR_COLUMN: (
            calibrateCounts(_column_values(spectrum, FLUX_BOXCAR_COUNTS_COLUMN, float) / binning)
            if FLUX_BOXCAR_COUNTS_COLUMN in spectrum.columns
            else None
        ),
    }
    columns = {name: np.where(isNoData, 0.0, values) for name, values in calibrated.items() if values is not None}
    if background is not None:
        columns[BACKGROUND_COUNTS_COLUMN] = np.where(isNoData, 0.0, background)
    return columns


def _response_factors_from_table(wavelengths: Any, tableWave: Any, tableResponse: Any) -> Any:
    """Interpolate the tabulated response onto the wavelengths in log space; NaN outside the valid table range.

    Table rows with a non-finite wavelength or a response that is not finite and strictly positive are ignored, and
    the remaining rows are sorted by wavelength. A ValueError is raised if no row remains.
    """
    import numpy as np

    wavelengths = np.asarray(wavelengths, dtype=float)
    tableWave = np.asarray(tableWave, dtype=float)
    tableResponse = np.asarray(tableResponse, dtype=float)
    isUsable = np.isfinite(tableWave) & np.isfinite(tableResponse) & (tableResponse > 0)
    if not isUsable.any():
        raise ValueError(
            "The RESPONSE table of the response product has no usable rows: "
            "every row has a non-finite wavelength or a response that is not finite and positive."
        )
    order = np.argsort(tableWave[isUsable], kind="stable")
    logResponse = np.interp(
        wavelengths,
        tableWave[isUsable][order],
        np.log(tableResponse[isUsable][order]),
        left=np.nan,
        right=np.nan,
    )
    return np.exp(logResponse)


def load_response_factors(responseFunction: str, wavelengths: Any, log: Any) -> Any:
    """*read the response product and return the response factor at each wavelength*

    The ``RESPONSE`` curve extension is interpolated in log space; wavelengths outside it get NaN. The factor scales
    flat-fielded electrons per second per unbinned pixel. A product from an older release has no basis card (see
    ``response_basis``) and is refused with a ValueError that asks for the response to be rebuilt.

    **Key Arguments:**

    - ``responseFunction`` -- path to the ``_RESP.fits`` product
    - ``wavelengths`` -- the wavelengths (nm) to evaluate
    - ``log`` -- logger

    **Return:**

    - ``responseFactors`` -- the response factor at each wavelength
    """
    import numpy as np
    from astropy.io import fits
    from astropy.table import Table

    from soxspipe.commonutils.response_basis import require_response_basis

    with fits.open(responseFunction) as hdul:
        require_response_basis(hdul[0].header, responseFunction)

    curve = Table.read(responseFunction, format="fits", hdu="RESPONSE")
    factors = _response_factors_from_table(wavelengths, np.asarray(curve["WAVE"]), np.asarray(curve["RESPONSE"]))
    outsideCount = int(np.count_nonzero(np.isnan(factors) & ~np.isnan(np.asarray(wavelengths, dtype=float))))
    if outsideCount > 0:
        log.info(f"{outsideCount} science samples lie outside the response curve range and were set to NaN.")
    return factors


def calibration_factors(
    wavelengths: Any, responseFunction: str, extinctionPath: str, airmass: float | None, arm: str, log: Any
) -> tuple[Any, Any]:
    """*the response factors and the extinction correction factors of a spectrum at its wavelengths*

    The 1D flux calibration and the 2D spectrum both read their factors here, so a column of the 2D spectrum is
    calibrated with the factors of the 1D spectrum at the same wavelength. The extinction is applied to the UV-VIS arms
    only: the NIR has none, and its factor is 1.

    **Key Arguments:**

    - ``wavelengths`` -- the wavelengths (nm) to evaluate
    - ``responseFunction`` -- path to the ``_RESP.fits`` product
    - ``extinctionPath`` -- path to the observatory extinction curve
    - ``airmass`` -- the mean airmass of the frames. Only a UV-VIS arm needs it
    - ``arm`` -- the arm of the spectrum
    - ``log`` -- logger

    **Return:**

    - ``responseFactors`` -- the response factor at each wavelength, NaN outside the response curve
    - ``extinctionFactors`` -- the extinction correction at each wavelength, or 1.0 for the NIR

    **Raises:**

    - ``ValueError`` -- if a UV-VIS arm has no airmass, or the response product cannot be used (see
      ``load_response_factors``)

    **Usage:**

    ```python
    responseFactors, extinctionFactors = calibration_factors(wave, responsePath, extinctionPath, airmass, arm, log)
    ```
    """
    from soxspipe.commonutils.toolkit import extinction_correction_factor

    if arm == "UVB" or arm == "VIS":
        if airmass is None:
            raise ValueError(
                f"No airmass is known for this {arm} spectrum, so it cannot be corrected for extinction; "
                "check the ESO TEL AIRM START and END cards of its raw frames"
            )
        extinctionFactors = extinction_correction_factor(wavelengths, extinctionPath, airmass)
    else:
        extinctionFactors = 1.0
    return load_response_factors(responseFunction, wavelengths, log), extinctionFactors


# OR YOU CAN REMOVE THE CLASS BELOW AND ADD A WORKER FUNCTION ... SNIPPET TRIGGER BELOW
# xt-worker-def


class flux_calibration:
    """
    *The worker class for the flux_calibration module*

    **Key Arguments:**

    - ``log`` -- logger
    - ``responseFunction`` -- the instrument response function.
    - ``extractedSpectrum`` -- the extracted science spectrum
    - ``settings`` -- the settings dictionary
    - ``qc`` -- the QC table whose ``to_header`` rows are written to the header of the spectrum table. Default *None*

    **Usage:**

    To setup your logger, settings and database connections, please use the ``fundamentals`` package (see tutorial here https://fundamentals.readthedocs.io/en/main/initialisation.html).

    To initiate a flux_calibration object, use the following:

    :::{todo}
        - add usage info
        - create a sublime snippet for usage
        - create cl-util for this class
        - add a tutorial about ``flux_calibration`` to documentation
        - create a blog post about what ``flux_calibration`` does
    :::

    ```python
    usage code
    ```

    """

    # Initialisation
    # 1. @flagged: what are the unique Attributes for each object? Add them
    # to __init__

    def __init__(
        self,
        log,
        responseFunction,
        extractedSpectrum,
        settings=False,
        airmass=1.0,
        exptime=1.0,
        extinctionPath="",
        arm="",
        header=None,
        recipeName="",
        startNightDate="",
        sofName="",
        debug=False,
        qc: pd.DataFrame | None = None,
    ):
        self.log = log
        # THE CALIBRATED TABLE REPLACES THE ``_SPECTRUM`` FILE THE EXTRACTION WROTE WITH THE QC CARDS, SO IT KEEPS THEM
        self.qc = qc
        log.debug("instantiating a new 'flux_calibration' object")
        self.settings = settings
        self.responseFunction = responseFunction
        self.extractedSpectrum = extractedSpectrum
        self.airmass = airmass
        self.exptime = exptime
        self.extinctionPath = extinctionPath
        self.arm = arm
        self.debug = debug
        self.header = header
        self.recipeName = recipeName
        self.startNightDate = startNightDate
        self.sofName = sofName

        import pandas as pd

        from soxspipe.commonutils import keyword_lookup
        from soxspipe.commonutils.toolkit import utility_setup

        self.kw = keyword_lookup(log=self.log, settings=self.settings).get

        self.qcDir, self.productDir = utility_setup(
            log=self.log,
            settings=settings,
            recipeName=recipeName,
            startNightDate=startNightDate,
        )
        self.products = pd.DataFrame()

        return

    def rectified_calibration(self) -> RectifiedCalibration:
        """*what this calibration used, as the bundle that calibrates the 2D spectrum the same way*

        **Return:**

        - ``calibration`` -- the response product, extinction curve, airmass, exposure time of one frame, arm and
          binning along the dispersion axis (read from the header, as ``calibrate`` reads it)

        **Usage:**

        ```python
        calibration = fluxCalibrator.rectified_calibration()
        ```
        """
        from soxspipe.commonutils.rectified_frame import RectifiedCalibration
        from soxspipe.commonutils.response_basis import dispersion_binning

        return RectifiedCalibration(
            responseFunction=self.responseFunction,
            extinctionPath=self.extinctionPath,
            airmass=self.airmass,
            exposureTime=self.exptime,
            arm=self.arm,
            binning=dispersion_binning(self.header, self.arm, self.kw),
        )

    def calibrate(self):
        """
        *flux calibrate the science spectrum*

        The calibrated spectrum is written to ``<SOF stem>_SPECTRUM.fits``. That file already holds the counts the
        extraction wrote, so the calibrated table replaces it and carries the same columns plus the calibrated ones:
        ``FLUX`` and ``ERR``, in front of ``FLUX_COUNTS`` and ``ERR_COUNTS``. ``ERR`` is ``ERR_COUNTS`` through exactly
        the factors of ``FLUX``. A stare spectrum, which carries a sky model and whose extraction recorded the width of
        its aperture in the QC table, also gets ``BGFLUX`` after ``ERR``: the sky times the aperture width, in
        electrons, through the same factors as ``FLUX`` (see ``background_counts``). It also gets ``BGFLUX_COUNTS``,
        the last column: the same sum in electrons, not divided by the binning and not calibrated, so it is on the
        basis of ``FLUX_COUNTS`` (DY-2787). The width is read from the QC table that ``horne_extraction`` wrote, so the
        recipe must pass the same ``qc`` object on to the calibration. An
        X-Shooter spectrum, which has ``VARIANCE``, keeps ``FLUX_CALIBRATED``, ``ERR_CALIBRATED`` and ``VARIANCE``.

        **Return:**

        - ``filePath`` -- the path to the spectrum table
        - ``products`` -- the products this step adds. It adds none, because the extraction registered the file

        **Usage:**

        :::{todo}
            - add usage info
            - create a sublime snippet for usage
            - create cl-util for this method
            - update the package tutorial if needed
        :::

        ```python
        usage code
        ```
        """
        self.log.debug("starting the ``calibrate`` method")

        import copy
        from contextlib import suppress

        import numpy as np
        import pandas as pd

        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.phase3 import (
            PER_ARM_MODE,
            absolute_flux_error,
            with_flux_calibration_cards,
            write_fits_table_to_disk,
        )
        from soxspipe.commonutils.response_basis import counts_per_unbinned_pixel, dispersion_binning

        flux_calibration = None
        instrument = self.settings.get("instrument", SOXS_INSTRUMENT) if self.settings else SOXS_INSTRUMENT
        isSoxs = instrument == SOXS_INSTRUMENT
        errorName = _require_spectrum_columns(self.extractedSpectrum, isSoxs)

        self.log.debug("completed the ``calibrate`` method")
        # STEP TO DO:

        # THE EXTINCTION CORRECTION AND THE RESPONSE FUNCTION
        responseFactors, extinctionCorrectionFactor = calibration_factors(
            self.extractedSpectrum["WAVE"],
            self.responseFunction,
            self.extinctionPath,
            self.airmass,
            self.arm,
            self.log,
        )

        # THE RESPONSE SCALES FLAT-FIELDED ELECTRONS PER UNBINNED PIXEL, SO A BINNED SPECTRUM IS SCALED DOWN FIRST
        binning = dispersion_binning(self.header, self.arm, self.kw)
        counts = counts_per_unbinned_pixel(self.extractedSpectrum, binning)

        def calibrate_counts(unbinnedCounts: Any) -> Any:
            """Pass counts per unbinned pixel through the exposure time, extinction and response factors."""
            return _calculate_flux_calibration(
                unbinnedCounts, self.exptime, responseFactors, extinctionCorrectionFactor
            )

        flux_calibration = calibrate_counts(counts)
        # THE ERROR IS THE ERROR OF THE COUNTS, PASSED THROUGH THE SAME FACTORS AS THE FLUX
        errorCalibrated = calibrate_counts(error_counts(self.extractedSpectrum) / binning)

        # THIS STEP HAS NO 1/SIGMA^2 WEIGHTING: IT MULTIPLIES BIN BY BIN, SO A BIN WITH NO DATA IS KEPT AT 0 RATHER THAN
        # LEFT OUT OF A SUM. IT STAYS 0 WHATEVER THE FACTORS ARE, SO NO NAN FROM THEM REACHES THE PRODUCT
        isNoData = no_data_mask(self.extractedSpectrum)
        flux_calibration = np.where(isNoData, 0.0, flux_calibration)
        errorCalibrated = np.where(isNoData, 0.0, errorCalibrated)
        # THE SKY UNDER THE OBJECT (BGFLUX) AND THE ROBUST BOXCAR SUM (FLUX_BOXCAR) GO THROUGH THE SAME FACTORS TOO,
        # WHEN THE SPECTRUM HAS THEM
        sideColumns = _calibrated_side_columns(
            self.extractedSpectrum, self.qc, isSoxs, binning, calibrate_counts, isNoData
        )

        fluxCalSpectrum = pd.DataFrame(
            _flux_calibrated_columns(
                self.extractedSpectrum, flux_calibration, errorCalibrated, isSoxs, errorName, sideColumns
            )
        )

        if self.debug:
            from matplotlib import pyplot as plt

            plt.plot(self.extractedSpectrum["WAVE"], flux_calibration * 10**-17)
            plt.xlabel("Wavelength (nm)")
            plt.ylabel("Flux (erg/cm2/s/Angstrom)")
            plt.show()

        header = copy.deepcopy(self.header)
        with suppress(KeyError):
            header.pop(self.kw("DPR_CATG"))
        with suppress(KeyError):
            header.pop(self.kw("DPR_TYPE"))
        with suppress(KeyError):
            header.pop(self.kw("DET_READ_SPEED"))
        with suppress(KeyError):
            header.pop(self.kw("CONAD"))
        with suppress(KeyError):
            header.pop(self.kw("GAIN"))
        with suppress(KeyError):
            header.pop(self.kw("RON"))

        set_header_card(header, self.kw("SEQ_ARM"), self.arm)
        set_header_card(header, self.kw("PRO_TYPE"), "REDUCED")
        set_header_card(header, self.kw("PRO_CATG"), f"SCI_SLIT_FLUX_{self.arm}".upper())
        if self.airmass is not None:
            set_header_card(
                header,
                self.kw("PRO_AIRM_MEAN"),
                float(self.airmass),
                "mean airmass of the frames in the product",
            )
        # A RESPONSE WAS APPLIED, SO THE SPECTRUM IS ABSOLUTE (DY-2357)
        header = with_flux_calibration_cards(
            header, isCalibrated=True, fluxErr=absolute_flux_error(self.arm, instrument)
        )

        filename = f"{self.sofName}{SPECTRUM_SUFFIX}.fits"
        filePath = f"{self.productDir}/{filename}"

        write_fits_table_to_disk(
            log=self.log,
            settings=self.settings,
            header=header,
            tables=[fluxCalSpectrum],
            filePath=filePath,
            qc=self.qc,
            phase3=PER_ARM_MODE,
            extname="SPECTRUM",
        )

        return filePath, self.products

    # xt-class-method

    # 5. @flagged: what actions of the base class(es) need ammending? ammend them here
    # Override Method Attributes
    # method-override-tmpx
