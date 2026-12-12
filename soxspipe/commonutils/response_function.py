#!/usr/bin/env python
"""
*Given a standard star extracted spectrum, generate the instrument response function needed to flux calibrate science spectra*

:Author:
    Marco Landoni & David Young

:Date Created:
    July 28, 2023
"""

import os
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.instrument_identifier import XSH_INSTRUMENT
from soxspipe.commonutils.response_basis import (
    RESPONSE_BASIS,
    RESPONSE_BASIS_COMMENT,
    RESPONSE_BASIS_KEYWORD,
    counts_per_unbinned_pixel,
    dispersion_binning,
)
from soxspipe.commonutils.response_fit import (
    _ResponseFitConvergenceError,
    fit_response_curve,
    resolve_response_settings,
)
from soxspipe.commonutils.toolkit import extinction_correction_factor

if TYPE_CHECKING:
    from collections.abc import Callable

    import numpy as np
    from astropy.io import fits

    from soxspipe.commonutils.order_blaze_curves import curve_samples

os.environ["TERM"] = "vt100"

__all__ = ["_ResponseFitConvergenceError", "response_function"]


QC_COLUMNS = (
    "soxspipe_recipe",
    "qc_name",
    "qc_value",
    "qc_unit",
    "qc_order",
    "qc_comment",
    "obs_date_utc",
    "reduction_date_utc",
    "to_header",
)
PRODUCT_COLUMNS = (
    "soxspipe_recipe",
    "product_label",
    "file_name",
    "file_type",
    "obs_date_utc",
    "reduction_date_utc",
    "product_desc",
    "file_path",
    "label",
)


def _table_or_empty(table: Any, columns: tuple[str, ...]) -> Any:
    """Return ``table`` if it is a data frame, otherwise an empty data frame with the production ``columns``."""
    import pandas as pd

    if isinstance(table, pd.DataFrame):
        return table
    return pd.DataFrame({column: pd.Series([], dtype="object") for column in columns})


def _sampled_response_table(wavelength: Any, response: Any) -> Any:
    """Return the response at each finite wavelength, sorted by wavelength, as a WAVE/RESPONSE table.

    RESPONSE carries the scale flux calibration applies: flux = counts / exptime * RESPONSE * 1e-17. The counts are
    flat-fielded electrons per unbinned pixel (see ``response_basis``); the unit uses ``ct`` because the FITS unit
    standard has no electron.
    """
    import astropy.units as u
    import numpy as np
    from astropy.table import Table

    wave = np.asarray(wavelength, dtype=float)
    values = np.asarray(response, dtype=float)
    isFinite = np.isfinite(wave)
    order = np.argsort(wave[isFinite], kind="stable")
    responseUnit = u.Unit("1e-17 erg / (cm2 s Angstrom)") / (u.ct / u.s)
    return Table({"WAVE": wave[isFinite][order] * u.nm, "RESPONSE": values[isFinite][order] * responseUnit})


class response_function:
    """
    *Given a standard star extracted spectrum, generate the instrument response function needed to flux calibrate science spectra*

    **Key Arguments:**
        - ``log`` -- logger
        - ``settings`` -- the settings dictionary
        - ``stdExtractionPath`` -- fits binary table containing the extracted standard spectrum
        - ``recipeName`` -- name of the recipe as it appears in the settings dictionary
        - ``settings`` --  the pipeline settings
        - ``sofName`` -- name of the originating SOF file
        - ``qcTable`` -- the data frame to collect measured QC metrics
        - ``productsTable`` -- the data frame to collect output products
        - ``startNightDate`` -- YYYY-MM-DD date of the observation night. Default ""
        - ``stdNotFlatExtractionPath`` -- fits binary table containing the extracted standard spectrum without flat correction. Default "".
        - ``orderJoins`` -- a list of tuples indicating the orders to be joined together in the response function fitting. Default None.
        - ``airmass`` -- the airmass of the standard for the UVB/VIS extinction correction: the ``mean_airmass`` of the
          raw frames that contributed to its extraction, as flux calibration uses (DY-1713). Required for UVB and VIS.
          Default None.
        - ``exptime`` -- the exposure time in seconds of one frame of the standard, which the counts are divided by. The
          recipe passes it, because the merged spectrum holds the summed exposure time of all its frames (DY-2356).
          Required.
        - ``orderJoinRatios`` -- the ``join_ratio`` of each order join that the standard's flat-fielded extractions
          measured (DY-2485), in any number per join. They are combined, chained from the reference order of the
          ``order-join-levels`` settings and stored in the ``ORDER_JOINS`` and ``ORDER_LEVELS`` extensions. Default
          ``()`` stores none.
        - ``orderCurveSamples`` -- the ``curve_samples`` of the arm's ``curve-orders`` that the standard's flat-fielded
          extractions collected (DY-2717). The curve of each order is measured from them after the response fit and
          stored in the ``ORDER_CURVES`` extension. Default ``()``

    **Usage:**

    To setup your logger, settings and database connections, please use the ``fundamentals`` package (`see tutorial here <http://fundamentals.readthedocs.io/en/latest/#tutorial>`_).

    To initiate a response_function object, use the following:

    ```python
    from soxspipe.commonutils import response_function
    from soxspipe.commonutils.sequence_airmass import mean_airmass, one_frame_exposure_time
    # THE RAW FRAMES THAT CONTRIBUTED TO THE STANDARD'S EXTRACTION
    airmass = mean_airmass([frame.header for frame in standardFrames], kw, log)
    # THE FRAMES SHARE ONE EXPOSURE TIME
    exptime = one_frame_exposure_time([frame.header for frame in standardFrames], kw)
    response = response_function(
        log=log,
        settings=settings,
        recipeName=recipeName,
        sofName=sofName,
        stdExtractionPath=stdExtractionPath
        qcTable=qcTable,
        productsTable=productsTable,
        startNightDate=startNightDate
        stdNotFlatExtractionPath=stdNotFlatExtractionPath,
        orderJoins=orderJoins,
        airmass=airmass,
        exptime=exptime,
    )
    qcTable, productsTable = response.get()
    ```
    """

    # THE JOIN RATIOS THE STANDARD'S FLAT-FIELDED EXTRACTIONS MEASURED, AND THE ORDER LEVELS BUILT FROM THEM (DY-2485)
    orderJoinRatios = ()
    orderLevels = None
    # THE CURVE SAMPLES THE STANDARD'S FLAT-FIELDED EXTRACTIONS COLLECTED, AND THE CURVES MEASURED FROM THEM, OR None
    # WHEN THE ARM LISTS NO CURVE ORDER (DY-2717)
    orderCurveSamples = ()
    orderCurves = None
    # THE ORDER JOINS OF THE STANDARD'S MERGE, KEYED "<RED>-<BLUE>", OR None (SET BY __init__)
    orderJoins = None

    def __init__(
        self,
        log,
        stdExtractionPath,
        recipeName,
        sofName,
        settings=False,
        qcTable=False,
        productsTable=False,
        startNightDate="",
        stdNotFlatExtractionPath="",
        orderJoins=None,
        airmass=None,
        *,
        exptime: float,
        orderJoinRatios: Sequence[Any] = (),
        orderCurveSamples: "Sequence[curve_samples]" = (),
    ):
        self.log = log
        log.debug("instansiating a new 'response_function' object")
        self.settings = settings
        self.stdExtractionPath = stdExtractionPath
        self.recipeSettings = settings["soxs-response"]
        self.instrument = self.settings["instrument"].lower()
        self.qc = _table_or_empty(qcTable, QC_COLUMNS)
        self.products = _table_or_empty(productsTable, PRODUCT_COLUMNS)
        self.recipeName = recipeName
        self.sofName = sofName
        self.orderJoins = orderJoins
        self.orderJoinRatios = tuple(orderJoinRatios)
        self.orderCurveSamples = tuple(orderCurveSamples)

        from astropy.io import fits
        from astropy.table import Table

        from soxspipe.commonutils import detector_lookup, keyword_lookup
        from soxspipe.commonutils.toolkit import get_calibrations_path

        # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
        # FOLDER
        self.kw = keyword_lookup(log=self.log, settings=self.settings).get
        kw = self.kw

        self.header = fits.getheader(self.stdExtractionPath)
        self.arm = self.header[kw("SEQ_ARM")].strip().upper()  # KW lookup
        self.detectorParams = detector_lookup(log=log, settings=settings).get(self.arm)
        self.dateObs = self.header[kw("DATE_OBS")]
        self.texp = float(exptime)
        self.dispersionBinning = dispersion_binning(self.header, self.arm, kw)

        # CONVERTING EXTRACTION (BACK) TO DATAFRAME
        self.stdExtractionDF = Table.read(self.stdExtractionPath, format="fits")
        self.stdExtractionDF = self.stdExtractionDF.to_pandas()

        # SORT BY COLUMN NAME
        self.stdExtractionDF.sort_values(["WAVE"], inplace=True, kind="stable")

        self.calibrationRootPath = get_calibrations_path(log=self.log, settings=self.settings)

        # GET THE ABSOLUTE STANDARD STAR FLUXES, ASSUMING TO HAVE 1-1 MAPPING BETWEEN OBJECT NAME IN THE FITS HEADER AND DATABASE
        stdAbsFluxDF = Table.read(
            self.calibrationRootPath + "/" + self.detectorParams["flux-standards"],
            format="fits",
        )
        self.stdAbsFluxDF = stdAbsFluxDF.to_pandas()
        # MAKE ALL COLUMNS UPPERCASE
        self.stdAbsFluxDF.columns = [d.upper() for d in self.stdAbsFluxDF.columns]

        # NAME: AKA
        stdAkas = {
            "LTT7987": "CD3017706",
            "EG274": "CD3810980",
            "LTT3218": "CD325613",
            "EG21": "CPD69177",
        }

        self.std_objName = ""
        for ii in kw("OBS_TARG_NAME"), kw("OBJECT"), kw("OBS_NAME"):
            if ii in self.header:
                self.std_objName += self.header[ii].strip().upper().replace(" ", "").replace("-", "").replace("_", "")

        for k, v in stdAkas.items():
            if v in self.std_objName:
                self.std_objName = k
                break

        for ii in self.stdAbsFluxDF.columns:
            if ii in self.std_objName:
                self.std_objName = ii
                break

        if stdNotFlatExtractionPath and len(stdNotFlatExtractionPath) > 1:
            # STD STAR GIVEN, READING THE NON FLAT FIELDED SPECTRUM
            self.stdExtractionNotFlatDF = Table.read(stdNotFlatExtractionPath, format="fits")
            self.stdExtractionNotFlatDF = self.stdExtractionNotFlatDF.to_pandas()

        self.log.print(f"STANDARD-STAR: {self.std_objName}")
        if airmass is None and self.arm in ("UVB", "VIS"):
            raise ValueError(
                f"No airmass is known for this {self.arm} standard star, so it cannot be corrected for extinction; "
                "check the ESO TEL AIRM START and END cards of its raw frames"
            )
        self.airmass = airmass

        from soxspipe.commonutils.toolkit import utility_setup

        self.qcDir, self.productDir = utility_setup(
            log=self.log,
            settings=settings,
            recipeName=recipeName,
            startNightDate=startNightDate,
        )

        return

    def get(self):
        """
        *get the response_function object*

        **Return:**
            - ``response_function`` -- a set of polynomial coefficients
        """
        self.log.debug("starting the ``get`` method")

        import numpy as np
        import pandas as pd
        from matplotlib import pyplot as plt
        from scipy.interpolate import interp1d
        from scipy.signal import savgol_filter

        from soxspipe.commonutils.fits_headers import set_header_card

        response_function = None

        # GET THE EXTRACTED STANDARD STAR'S WAVELENGTH AND FLUX
        stdExtWave = self.stdExtractionDF["WAVE"].values
        # FLAT-FIELDED ELECTRONS PER UNBINNED PIXEL: THE FLAT HAS ALREADY DIVIDED OUT THE PIXEL SCALE
        stdExtFlux = counts_per_unbinned_pixel(self.stdExtractionDF, self.dispersionBinning)
        stdExtWaveNotFlat = self.stdExtractionNotFlatDF["WAVE"].values
        stdExtFluxNotFlat = self.stdExtractionNotFlatDF["FLUX_DENSITY_COUNTS"].values

        if self.std_objName not in self.stdAbsFluxDF.columns:
            message = (
                f"Standard star {self.std_objName} not found in the static calibration database. "
                f"The available STDs are {', '.join(self.stdAbsFluxDF.columns[1:])}"
            )
            self.log.error(message)
            raise LookupError(message)

        # SELECTING ROWS IN THE INTERESTED WAVELENGTH RANGE ADDING A MARGIN TO THE RANGE
        stdAbsFluxDF = self.stdAbsFluxDF
        stdAbsFluxDF = stdAbsFluxDF[
            (stdAbsFluxDF["WAVE"] > np.min(stdExtWaveNotFlat) - 10)
            & (stdAbsFluxDF["WAVE"] < 10 + np.max(stdExtWaveNotFlat))
        ]

        # FLUX IS CONVERTED IN ERG / CM2 / S / ANGs
        self.std_wavelength_to_abs_flux = interp1d(
            np.array(stdAbsFluxDF["WAVE"]),
            np.array(stdAbsFluxDF[self.std_objName]) * 10**17,
            kind="next",
            fill_value="extrapolate",
        )

        # THE NOT-FLATTENED FLUX DENSITY IS ELECTRONS PER NM; DIVIDING BY 10 CONVERTS IT TO ELECTRONS PER ANGSTROM
        stdExtFluxNotFlat = stdExtFluxNotFlat / 10.0

        # NOW DIVIDING FOR THE EXPOSURE TIME
        stdExtFlux = stdExtFlux / self.texp
        stdExtFluxNotFlat = stdExtFluxNotFlat / self.texp

        if False:
            plt.plot(stdExtWave, stdExtFlux)
            plt.xlabel("Wavelength (nm)")
            plt.ylabel("Extracted Flux (counts/s)")
            plt.title("Extracted Standard Star Spectrum")
            plt.grid()
            plt.show()

            plt.plot(stdAbsFluxDF["WAVE"], stdAbsFluxDF[self.std_objName] * 10**17)
            plt.xlabel("Wavelength (nm)")
            plt.ylabel("Absolute Flux (erg/s/cm²/Å)")
            plt.title("Absolute Standard Star Spectrum")
            plt.grid()
            plt.show()
        # GETTING EFFICIENCY
        stdEfficiencyEstimate = None
        # USING THE STD STAR SPECTRUM THAT IS NOT CORRECTED BY FLAT
        try:
            # CONSTANTS FOR CALCULATIONS
            c = 3 * 10**10  # SPEED OF LIGHT IN CM/S
            h = 6.63 * 10**-27  # PLANCK'S CONSTANT IN ERG·S

            # TELESCOPE AREA BASED ON THE INSTRUMENT
            if self.instrument == XSH_INSTRUMENT:  # noqa: SIM108
                # VLT TELESCOPE AREA (IN CM²)
                area = 400 * 400 * 3.14
            else:
                # NTT TELESCOPE AREA (IN CM²)
                area = 89000

            # EXTRACT WAVELENGTH VALUES AND COMPUTE ABSOLUTE FLUX
            wavelength = stdExtWaveNotFlat
            abs_flux = self.std_wavelength_to_abs_flux(wavelength) * 10**-17
            # CONVERT WAVELENGTH FROM NM TO CM
            wavelength_in_cm = wavelength * 10**-7

            # COMPUTE THE ABSOLUTE PHOTON FLUX OF THE STANDARD STAR
            hc = h * c  # PRECOMPUTE PLANCK'S CONSTANT * SPEED OF LIGHT
            stdAbsPhotonFlux = (abs_flux * wavelength_in_cm / hc) * area

            # COMPUTE THE EFFICIENCY ESTIMATE
            stdEfficiencyEstimate = stdExtFluxNotFlat / stdAbsPhotonFlux
            # Change backend to MacOSX
            if False:
                import matplotlib

                matplotlib.use("MacOSX")
                from matplotlib import pyplot as plt

                print(self.texp)
                plt.plot(
                    wavelength,
                    stdExtFluxNotFlat,
                    label="Extracted Flux (not flat corrected)",
                )
                plt.plot(wavelength, stdAbsPhotonFlux, label="Absolute Photon Flux")
                plt.plot(wavelength, stdEfficiencyEstimate, label="Efficiency Estimate")
                plt.xlabel("Wavelength (nm)")
                plt.ylabel("Efficiency")
                plt.title("Efficiency Estimate")
                plt.grid()
                plt.legend()
                plt.show()

            # APPLY SAVITZKY-GOLAY FILTER TO SMOOTH THE EFFICIENCY ESTIMATE
            stdEfficiencyEstimate = savgol_filter(stdEfficiencyEstimate, 21, 2)
        except Exception as e:
            print(e)
            # LANDING HERE NO STD STAR SPECTRUM WITHOUT FLAT CORRECTION IS PROVIDED
            stdEfficiencyEstimate = None
            pass

        # APPLYING EXTINCTION CORRECTION
        if self.arm == "UVB" or self.arm == "VIS":
            extCorrectionFactor = extinction_correction_factor(
                stdExtWave,
                self.calibrationRootPath + "/" + self.detectorParams["extinction"],
                self.airmass,
            )
            if False:
                from matplotlib import pyplot as plt

                plt.plot(stdExtWave, extCorrectionFactor)
                plt.xlabel("Wavelength (nm)")
                plt.ylabel("Extinction Correction Factor")
                plt.title("Extinction Correction Factor vs Wavelength")
                plt.grid()
                plt.show()
            stdExtFlux = stdExtFlux * extCorrectionFactor

        # A SAMPLE WITH ZERO EXTRACTED FLUX GIVES A NON-FINITE RATIO; `mask_response_samples` DROPS AND REPORTS IT
        with np.errstate(divide="ignore", invalid="ignore"):
            self.response_function_raw = self.std_wavelength_to_abs_flux(stdExtWave) / stdExtFlux
        fit, fitSettings = self._fit_response(stdExtWave, self.response_function_raw)
        self.response_function_raw = fit.ratio
        qcWarnings = self._add_response_qcs(fit, fitSettings)
        self._record_order_levels()
        self._record_order_curves(fit.evaluate)

        # WRITE RESPONSE FUNCTION TO FITS BINARY TABLE
        self.write_response_function_to_file(wavelength=stdExtWave, response=fit.evaluate(stdExtWave))

        if stdEfficiencyEstimate is not None:
            # CREATE A DATAFRAME FOR EFFICIENCY ESTIMATE
            stdEfficiencyEstimateDF = pd.DataFrame({"WAVE": stdExtWaveNotFlat, "EFFICIENCY": stdEfficiencyEstimate})
            # WRITE THE EFFICIENCY ESTIMATE TO FITS BINARY TABLE
            from soxspipe.commonutils.phase3 import write_fits_table_to_disk
            from soxspipe.commonutils.toolkit import add_snr_efficiency_qcs

            filename = f"{self.sofName}_EFFICIENCY.fits"
            filepath = f"{self.productDir}/{filename}"

            header = self._per_frame_header()
            set_header_card(header, self.kw("SEQ_ARM").upper(), self.arm)
            set_header_card(header, self.kw("PRO_TYPE").upper(), "REDUCED")
            set_header_card(header, self.kw("PRO_CATG").upper(), f"EFFICIENCY_TAB_{self.arm}".upper())

            self.qc = add_snr_efficiency_qcs(
                log=self.log,
                spectrumDF=stdEfficiencyEstimateDF,
                qcTable=self.qc,
                orderJoins=self.orderJoins,
                recipeName=self.recipeName,
                dateObs=self.dateObs,
                arm=self.arm,
            )

            write_fits_table_to_disk(
                log=self.log,
                settings=self.settings,
                header=header,
                tables=[stdEfficiencyEstimateDF],
                filePath=filepath,
                qc=self.qc,
            )

            self._register_product("EFFICIENCY", filename, "FITS", "SOXS efficiency estimate", filepath, "QC")

        self.plot_response_curve(
            stdExtWave=stdExtWave,
            stdExtWaveNotFlat=stdExtWaveNotFlat,
            stdExtFlux=stdExtFlux,
            fit=fit,
            fitSettings=fitSettings,
            stdEfficiencyEstimate=stdEfficiencyEstimate,
            qcWarnings=qcWarnings,
        )

        return self.qc, self.products, False

    def _record_order_levels(self) -> None:
        """*combine the standard's join ratios into order levels and record their QCs (DY-2485)*

        Sets ``self.orderLevels``, which stays *None* only when the arm's correction is switched off. A join that could
        not be measured logs a WARNING and its QC reads ``not measured``; the recipe does not fail. When the standard's
        extractions measured no ratio at all, a WARNING says so and every join of its merge is stored at 1.0, so a
        science frame that uses this response still finds the extensions. Updates ``self.qc``.
        """
        from soxspipe.commonutils.order_join_levels import (
            levels_from_ratios,
            order_levels_qc_rows,
            read_order_level_settings,
            unmeasured_join_ratios,
        )
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        levelSettings = read_order_level_settings(self.settings, self.arm)
        if levelSettings is None:
            self.orderLevels = None
            return
        ratios = self.orderJoinRatios
        if not ratios:
            self.log.warning(
                f"No order join level ratio was measured on the {self.arm} flux standard, so every order keeps level "
                "factor 1.0."
            )
            ratios = unmeasured_join_ratios(self.orderJoins, "no ratio was measured on the standard")
        self.orderLevels = levels_from_ratios(
            ratios, levelSettings.referenceOrder, self.log, skipJoins=levelSettings.skipJoins
        )
        reductionDate = utcnow_string()
        for row in order_levels_qc_rows(self.orderLevels):
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName=row["name"],
                qcValue=row["value"],
                qcComment=row["comment"],
                obsDateUtc=self.dateObs,
                reductionDateUtc=reductionDate,
                toHeader=True,
            )
        summary = ", ".join(f"{order}: {one.factor:.4f}" for order, one in sorted(self.orderLevels.factors.items()))
        self.log.print(f"\tOrder level factors (reference order {self.orderLevels.referenceOrder}): {summary}")

    def _record_order_curves(self, responseAt: "Callable[[np.ndarray], np.ndarray]") -> None:
        """*measure the curve of each of the arm's curve orders from the standard's samples (DY-2717)*

        Sets ``self.orderCurves``, which stays *None* when the arm lists no curve order. Each curve is the absolute
        catalogue / (order counts per second x response) in each bin (see ``order_blaze_curves``). A listed order with
        no curve logs a WARNING; the recipe does not fail, and the order keeps its flat-fielded shape in science
        spectra.

        **Key Arguments:**

        - ``responseAt`` -- the fitted response at given wavelengths
        """
        import numpy as np

        from soxspipe.commonutils.order_blaze_curves import measure_order_curves, read_curve_orders

        curveOrders = read_curve_orders(self.settings, self.arm)
        if not curveOrders:
            self.orderCurves = None
            return

        def calibration(wavelength: np.ndarray) -> np.ndarray:
            # THE MERGED COUNTS THE RESPONSE IS FITTED TO ARE PER SECOND AND PER UNBINNED PIXEL
            scale = responseAt(wavelength) / (
                self.texp * self.dispersionBinning * self.std_wavelength_to_abs_flux(wavelength)
            )
            if self.arm in ("UVB", "VIS"):
                scale = scale * extinction_correction_factor(
                    wavelength, self.calibrationRootPath + "/" + self.detectorParams["extinction"], self.airmass
                )
            return np.asarray(scale, dtype=float)

        self.orderCurves = measure_order_curves(self.orderCurveSamples, calibration)
        missing = [order for order in curveOrders if order not in self.orderCurves]
        if missing:
            self.log.warning(
                f"No correction curve was measured for {self.arm} order {', '.join(map(str, missing))} on the flux "
                "standard, so science spectra keep its flat-fielded shape."
            )
        for order, curve in sorted(self.orderCurves.items()):
            nodes = ", ".join(f"{w:.1f}: {f:.3f}" for w, f in zip(curve.wavelength, curve.factor, strict=True))
            self.log.print(f"\tOrder {order} correction curve (nm: factor): {nodes}")

    def _register_product(self, productLabel, fileName, fileType, productDesc, filePath, label):
        """*append one row describing an output product to the products table*

        **Key Arguments:**

        - ``productLabel`` -- the product label, for example ``RESPONSE_FUNC``
        - ``fileName`` -- the product file name
        - ``fileType`` -- the file type, for example ``FITS``
        - ``productDesc`` -- a short description of the product
        - ``filePath`` -- the path to the product file
        - ``label`` -- ``PROD`` for a data product or ``QC`` for a quality-control product
        """
        from datetime import datetime

        import pandas as pd

        self.products = pd.concat(
            [
                self.products,
                pd.DataFrame(
                    [
                        {
                            "soxspipe_recipe": self.recipeName,
                            "product_label": productLabel,
                            "file_name": fileName,
                            "file_type": fileType,
                            "obs_date_utc": self.dateObs,
                            "reduction_date_utc": datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S"),
                            "product_desc": productDesc,
                            "file_path": filePath,
                            "label": label,
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )

    def _fit_response(self, stdExtWave, rawRatio):
        """*fit the spline response curve to the raw ratio of catalogue to extracted flux*

        **Key Arguments:**

        - ``stdExtWave`` -- the extracted standard star wavelengths (nm)
        - ``rawRatio`` -- the raw response at each wavelength

        **Return:**

        - ``fit`` -- the ``ResponseFit``
        - ``fitSettings`` -- the complete settings for this arm
        """
        fitSettings = resolve_response_settings(self.recipeSettings, self.arm, self.instrument)
        try:
            fit = fit_response_curve(stdExtWave, rawRatio, fitSettings, log=self.log)
        except _ResponseFitConvergenceError as e:
            self.log.print("fail")
            raise Exception("The fitting of response function did not converge!") from e.originalError
        return fit, fitSettings

    def _add_response_qcs(self, fit, fitSettings):
        """*measure the response fit QCs, add them to the QC table and log any out of tolerance*

        **Return:**

        - ``qcWarnings`` -- one message per out-of-tolerance measure. The recipe never fails because of them.
        """
        from soxspipe.commonutils.response_qc import measure_response_qcs, response_qc_rows, response_qc_warnings

        measures = measure_response_qcs(fit, fitSettings["selfcal_bands"])
        self.qc = response_qc_rows(self.qc, measures, self.recipeName, self.dateObs)
        qcWarnings = response_qc_warnings(measures, fitSettings)
        for message in qcWarnings:
            self.log.info(f"Response QC out of tolerance: {message}")
        return qcWarnings

    def plot_response_curve(
        self,
        stdExtWave,
        stdExtWaveNotFlat,
        stdExtFlux,
        fit,
        fitSettings,
        stdEfficiencyEstimate,
        qcWarnings,
    ):
        """*generate a QC plot for the response curve*

        **Key Arguments:**

        - ``stdExtWave`` -- the extracted standard star wavelength
        - ``stdExtWaveNotFlat`` -- the extracted standard star wavelength (not flattened)
        - ``stdExtFlux`` -- the flat-fielded standard star flux, in e-/s per unbinned pixel and extinction corrected
        - ``fit`` -- the ``ResponseFit``
        - ``fitSettings`` -- the settings for this arm, which hold the masked regions
        - ``stdEfficiencyEstimate`` -- the estimated instrument efficiency
        - ``qcWarnings`` -- out-of-tolerance QC messages, shown in red in the plot title

        **Return:**
            - `plotFilePath` -- the path to the QC plot PDF
        """
        from soxspipe.commonutils.toolkit import save_qc_plot

        self.log.debug("starting the ``plot_response_curve`` method")

        import matplotlib.pyplot as plt

        from soxspipe.commonutils.response_plot import draw_response_qc_figure

        fig = draw_response_qc_figure(
            fit=fit,
            fitSettings=fitSettings,
            stdExtWave=stdExtWave,
            stdExtFlux=stdExtFlux,
            absFlux=self.std_wavelength_to_abs_flux(stdExtWave),
            stdExtWaveNotFlat=stdExtWaveNotFlat,
            stdEfficiencyEstimate=stdEfficiencyEstimate,
            objName=self.std_objName,
            qcWarnings=qcWarnings,
        )

        plotFilename = self.sofName + "_RESPONSE.pdf"
        plotFilePath = f"{self.qcDir}/{plotFilename}"
        try:
            save_qc_plot(plotFilePath, figure=fig)
        finally:
            plt.close(fig)

        self._register_product("RESPONSE_QC_PLOT", plotFilename, "PDF", "Response curve QC plot.", plotFilePath, "QC")

        if False:
            plt.show()

        self.log.debug("completed the ``plot_response_curve`` method")
        return plotFilePath

    def _per_frame_header(self) -> "fits.Header":
        """*a copy of the standard's header whose EXPTIME is the exposure time of one frame*

        The response and efficiency values are per frame, so their products state one frame's time, not the summed
        time of the stack (DY-2356).
        """
        import copy

        from soxspipe.commonutils.fits_headers import set_header_card

        header = copy.deepcopy(self.header)
        set_header_card(header, self.kw("EXPTIME"), self.texp, "[s] Exposure time of one frame of the standard")
        return header

    def write_response_function_to_file(self, wavelength: Any, response: Any) -> str:
        """*write out the response curve*

        The ``RESPONSE`` extension holds the fitted spline response at each finite ``wavelength``, sorted by wavelength.
        Flux calibration reads it. With order levels (DY-2485), the ``ORDER_JOINS`` and ``ORDER_LEVELS`` extensions
        follow it (see ``order_join_levels.order_levels_hdus``). With curve orders (DY-2717), the ``ORDER_CURVES``
        extension comes last (see ``order_blaze_curves.order_curves_hdu``).

        **Key Arguments:**

        - ``wavelength`` -- the wavelengths (nm) of the extracted standard-star spectrum
        - ``response`` -- the fitted response at each of those wavelengths

        **Return:**

        - ``responseCurvePath`` -- path to the saved file
        """
        self.log.debug("starting the ``write_response_function_to_file`` method")

        from astropy.io import fits

        from soxspipe.commonutils.air_wavelength import mark_air_wavelength_columns
        from soxspipe.commonutils.atomic_fits import write_hdulist_atomically
        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.phase3 import add_qc_to_header

        arm = self.arm
        kw = self.kw

        filename = self.sofName + "_RESP.fits"

        header = self._per_frame_header()

        filePath = f"{self.productDir}/{filename}"

        set_header_card(header, kw("SEQ_ARM").upper(), arm)
        set_header_card(header, kw("PRO_TYPE").upper(), "REDUCED")
        set_header_card(header, kw("PRO_CATG").upper(), f"RESP_TAB_{arm}".upper())
        set_header_card(header, RESPONSE_BASIS_KEYWORD, RESPONSE_BASIS, RESPONSE_BASIS_COMMENT)

        # WRITE QCs TO HEADERS
        add_qc_to_header(header, self.qc)

        priHDU = fits.PrimaryHDU(header=header)

        curveHDU = fits.table_to_hdu(_sampled_response_table(wavelength, response))
        curveHDU.name = "RESPONSE"
        mark_air_wavelength_columns(curveHDU, kw)

        hduList = fits.HDUList([priHDU, curveHDU])
        if self.orderLevels is not None:
            from soxspipe.commonutils.order_join_levels import order_levels_hdus

            hduList.extend(order_levels_hdus(self.orderLevels))
        if self.orderCurves is not None:
            from soxspipe.commonutils.order_blaze_curves import order_curves_hdu

            hduList.append(order_curves_hdu(self.orderCurves))
        hduList.verify("fix")
        write_hdulist_atomically(hduList, filePath, checksum=True, overwrite=True)

        self._register_product("RESPONSE_FUNC", filename, "FITS", "Response function curve.", filePath, "PROD")

        self.log.debug("completed the ``write_response_function_to_file`` method")
        return filePath
