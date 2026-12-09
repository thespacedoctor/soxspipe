#!/usr/bin/env python
"""
*correct the NIR wavelength scale of a star spectrum with the measured shift of its telluric lines (DY-2462)*

Skyline tuning puts the wavelength scale on the centre of the slit, because the sky fills the slit. A star that sits
off centre across a wide slit is dispersed onto other pixels, so its spectrum, and the telluric lines in it, read at
a shifted wavelength. DY-2288 showed that in the NIR this shift is one constant offset in detector pixels per
extraction: a line reads ``p`` times the local dispersion (``pixelScaleNm``) too long.

The offset is fitted from the telluric bands that ``telluric_shift`` measured (``p = Σ w_b d_b s_b / Σ w_b d_b²``,
``w_b = 1 / (e_b² + floor²)``), and ``p × pixelScaleNm`` is subtracted from every pixel of every order. One measured
band is enough. With no measured band nothing changes. Slit-filling emission, such as the lines of a host galaxy,
moves with the correction although the skyline scale was right for it: the correction is for the point source.

The correction applies to the NIR arm in the 5 arcsec slit only, until a cross-slit offset test (DY-2464) shows that
the narrow-slit shifts are centring offsets.

Author
: David Young

Date Created
: December 9, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd

    from soxspipe.commonutils.telluric_shift import telluric_shift_result

# THE RECIPE SETTING (NIR BLOCKS ONLY) THAT SWITCHES THE CORRECTION ON. A SETTINGS FILE WITHOUT THE KEY APPLIES NOTHING
APPLY_SETTING = "apply-telluric-shift"
# THE ONLY ARM AND THE ONLY SLIT WIDTHS (ARCSEC) THAT ARE CORRECTED (DY-2288 RULINGS 2 AND 7)
CORRECTED_ARM = "NIR"
CORRECTED_SLIT_WIDTHS_ARCSEC = (5.0,)
# THE LINE-LIST ERROR FLOOR (DY-1969) ADDED TO EACH BAND'S ERROR IN THE FIT WEIGHTS, AND THE PER-EXTRACTION
# REPEATABILITY SCATTER (DY-2288 CHECK (b)) ADDED TO THE SYSTEMATIC ERROR, BOTH IN nm
LINE_LIST_FLOOR_NM = 0.015
REPEATABILITY_SCATTER_NM = 0.011
# THE HEADER FLAG AND THE SYSTEMATIC-ERROR ROW, WHICH ``wavelength_keywords`` READS FOR SPEC_SYE
TELL_CORR_QC = "TELL CORR"
TELL_CORR_ERROR_QC = "TELL CORR ERR"
# DECIMALS OF A PIXEL OFFSET WRITTEN TO THE QC TABLE
PX_DECIMALS = 4
# DECIMALS OF A WAVELENGTH (nm) WRITTEN TO THE QC TABLE, AS FOR THE TELL SHIFT ROWS
NM_DECIMALS = 5


@dataclass(frozen=True)
class telluric_correction:
    """*the wavelength correction fitted to the telluric bands of one extraction*

    **Key Arguments:**

    - ``offsetPx`` -- the pixel offset ``p``: the star's lines read ``p × pixelScaleNm`` too long
    - ``offsetErrorPx`` -- the 1 sigma error of ``p``, with the line-list floor in the weights
    - ``bandShiftsNm`` -- ``{band: p × d_b}``, the wavelength shift removed at each band that has catalogue lines in
      the orders, with ``d_b`` the median pixel scale at those lines
    - ``errorNm`` -- the systematic error of the corrected wavelengths: ``offsetErrorPx`` times the largest median
      pixel scale of the orders, combined in quadrature with the repeatability scatter. Phase 3 ``SPEC_SYE``
    """

    offsetPx: float
    offsetErrorPx: float
    bandShiftsNm: Mapping[str, float] = field(default_factory=dict)
    errorNm: float = 0.0

    def __post_init__(self) -> None:
        object.__setattr__(self, "bandShiftsNm", MappingProxyType(dict(self.bandShiftsNm)))

    def __reduce__(self) -> tuple[type, tuple[float, float, dict[str, float], float]]:
        # A MAPPINGPROXY CANNOT BE PICKLED, SO PICKLE (AND DEEP-COPY) THROUGH A PLAIN DICT
        return (type(self), (self.offsetPx, self.offsetErrorPx, dict(self.bandShiftsNm), self.errorNm))

    def correction_nm(self, pixelScaleNm: np.ndarray) -> np.ndarray:
        """*the wavelength shift (nm) to add to pixels of the given pixel scales*

        **Key Arguments:**

        - ``pixelScaleNm`` -- the pixel scale (nm per pixel, positive) of each pixel

        **Return:**

        - ``shiftNm`` -- ``-offsetPx × pixelScaleNm``
        """
        import numpy as np

        return -self.offsetPx * np.asarray(pixelScaleNm, dtype=float)


def correction_wanted(recipeSettings: Mapping[str, Any], arm: str, slitName: Any, log: Any) -> tuple[bool, str]:
    """*whether an extraction gets the telluric correction, and why not when it does not*

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe settings, with the arm block merged in
    - ``arm`` -- the arm of the extraction
    - ``slitName`` -- the slit name of the science frames, for example ``SLIT5.0``
    - ``log`` -- logger. A setting that is not ``True`` or ``False`` logs a warning

    **Return:**

    - ``isWanted`` -- *True* for the NIR arm in a corrected slit with the setting ``True``
    - ``reason`` -- a log line that says why the correction is or is not applied
    """
    from soxspipe.commonutils.wavelength_keywords import slit_width_arcsec

    switchedOn = recipeSettings.get(APPLY_SETTING, False)
    if not isinstance(switchedOn, bool):
        log.warning(
            f"The `{APPLY_SETTING}` setting must be True or False, not {switchedOn!r}; "
            "the telluric-line shift is not applied"
        )
        return False, f"the `{APPLY_SETTING}` setting is not True or False"
    if not switchedOn:
        return False, f"the `{APPLY_SETTING}` setting is off or absent"
    if str(arm).upper() != CORRECTED_ARM:
        return False, f"only the {CORRECTED_ARM} arm is corrected"
    width = slit_width_arcsec(slitName) if slitName is not None else None
    if width is None or width not in CORRECTED_SLIT_WIDTHS_ARCSEC:
        return False, f"only the 5 arcsec slit is corrected (slit {slitName})"
    return True, f"the {CORRECTED_ARM} {slitName} slit is corrected"


def _pixel_scale_at(orderSpectra: pd.DataFrame, order: Any, wavelengthNm: np.ndarray) -> np.ndarray:
    """*the pixel scale (nm) of one order interpolated at the given wavelengths, NaN when the order has none*"""
    import numpy as np
    import pandas as pd

    rows = orderSpectra.loc[orderSpectra["order"] == order].sort_values("wavelengthMean", kind="stable")
    wavelengths = rows["wavelengthMean"].to_numpy(float)
    scales = pd.to_numeric(rows["pixelScaleNm"], errors="coerce").to_numpy(float)
    # A NaN SCALE WOULD SPREAD TO ITS NEIGHBOURS IN np.interp, SO ONLY FINITE PIXELS ARE INTERPOLATED
    isFinite = np.isfinite(wavelengths) & np.isfinite(scales)
    if not isFinite.any():
        return np.full(np.shape(wavelengthNm), np.nan)
    return np.interp(wavelengthNm, wavelengths[isFinite], scales[isFinite])


def _catalogue_band_scales_nm(orderSpectra: pd.DataFrame, lines: pd.DataFrame) -> dict[str, float]:
    """*the median pixel scale at the catalogue lines of each band that the orders cover*"""
    import numpy as np

    scales: dict[str, list[float]] = {}
    for order, rows in orderSpectra.groupby("order", sort=True):
        low, high = rows["wavelengthMean"].min(), rows["wavelengthMean"].max()
        inside = lines.loc[(lines["WAVELENGTH"] > low) & (lines["WAVELENGTH"] < high)]
        for band, values in inside.groupby("BAND", sort=False):
            at = _pixel_scale_at(orderSpectra, order, values["WAVELENGTH"].to_numpy(float))
            scales.setdefault(str(band), []).extend(at[np.isfinite(at)].tolist())
    return {band: float(np.median(values)) for band, values in scales.items() if values}


def _measured_band_terms(result: telluric_shift_result, orderSpectra: pd.DataFrame) -> pd.DataFrame:
    """*one row per measured band: its shift ``s``, error ``e`` and median dispersion ``d`` of its gated lines (nm)*

    A band whose ``s``, ``e`` or ``d`` is not finite, or whose ``d`` is not positive, is left out: it would make the
    fitted offset NaN or infinite.
    """
    import numpy as np
    import pandas as pd

    from soxspipe.commonutils.telluric_shift import good_lines

    good = good_lines(result.lines)
    rows = []
    for band in result.bands.loc[result.bands["isMeasured"]].itertuples():
        bandLines = good.loc[good["band"] == band.band]
        scales = np.concatenate(
            [
                _pixel_scale_at(orderSpectra, order, orderLines["lineNm"].to_numpy(float))
                for order, orderLines in bandLines.groupby("order", sort=True)
            ]
            or [np.array([], dtype=float)]
        )
        scales = scales[np.isfinite(scales)]
        dispersion = float(np.median(scales)) if scales.size else np.nan
        rows.append({"band": band.band, "s": band.shiftNm, "e": band.errorNm, "d": dispersion})
    terms = pd.DataFrame(rows, columns=["band", "s", "e", "d"])
    values = terms[["s", "e", "d"]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    isValid = np.isfinite(values).all(axis=1) & (values[:, 2] > 0)
    return terms.loc[isValid].reset_index(drop=True)


def fit_telluric_correction(
    result: telluric_shift_result, orderSpectra: pd.DataFrame, lines: pd.DataFrame, log: Any
) -> telluric_correction | None:
    """*fit one pixel offset to the measured telluric bands of an extraction*

    **Key Arguments:**

    - ``result`` -- the ``telluric_shift_result`` of the extraction
    - ``orderSpectra`` -- the extracted orders the shift was measured on (``order``, ``wavelengthMean``,
      ``pixelScaleNm``)
    - ``lines`` -- the telluric line list of the arm (``BAND``, ``WAVELENGTH``)
    - ``log`` -- logger. A measured band that cannot be used, or a fit that is not finite, logs a warning

    **Return:**

    - ``correction`` -- the ``telluric_correction``, or *None* when no band passed the gate, no measured band has a
      finite shift, error and positive pixel scale, or the fitted offset or its error is not finite
    """
    import numpy as np
    import pandas as pd

    nMeasured = int(result.bands["isMeasured"].sum())
    terms = _measured_band_terms(result, orderSpectra)
    if terms.empty:
        if nMeasured:
            log.warning(
                "The telluric-line shift is not applied: no measured band has a finite shift, error and positive "
                "pixel scale"
            )
        return None
    weights = 1.0 / (terms["e"].to_numpy(float) ** 2 + LINE_LIST_FLOOR_NM**2)
    dispersions = terms["d"].to_numpy(float)
    normal = float(np.sum(weights * dispersions**2))
    offsetPx = float(np.sum(weights * dispersions * terms["s"].to_numpy(float)) / normal)
    offsetErrorPx = float(1.0 / np.sqrt(normal))
    orderScalesNm = pd.to_numeric(orderSpectra["pixelScaleNm"], errors="coerce").groupby(orderSpectra["order"])
    largestScaleNm = float(orderScalesNm.median().max())
    errorNm = float(np.hypot(offsetErrorPx * largestScaleNm, REPEATABILITY_SCATTER_NM))
    if not np.isfinite([normal, offsetPx, errorNm]).all():
        log.warning(
            f"The telluric-line shift is not applied: the fit is not finite (offset {offsetPx} px, error {errorNm} nm)"
        )
        return None
    bandShiftsNm = {band: offsetPx * scale for band, scale in _catalogue_band_scales_nm(orderSpectra, lines).items()}
    return telluric_correction(offsetPx, offsetErrorPx, bandShiftsNm, errorNm)


def apply_telluric_correction(orderSpectra: pd.DataFrame, correction: telluric_correction) -> pd.DataFrame:
    """*subtract the fitted offset times each pixel's scale from its wavelength, in a new data-frame*

    **Key Arguments:**

    - ``orderSpectra`` -- the extracted orders (``wavelengthMean``, ``pixelScaleNm``). Not changed
    - ``correction`` -- the ``telluric_correction``

    **Return:**

    - ``corrected`` -- a copy with the corrected ``wavelengthMean``
    """
    import pandas as pd

    corrected = orderSpectra.copy()
    scales = pd.to_numeric(corrected["pixelScaleNm"], errors="coerce").to_numpy(float)
    corrected["wavelengthMean"] = corrected["wavelengthMean"].to_numpy(float) + correction.correction_nm(scales)
    return corrected


def record_correction_qcs(
    qcTable: pd.DataFrame,
    correction: telluric_correction | None,
    recipeName: str,
    dateObs: str,
    reductionDateUtc: str,
) -> pd.DataFrame:
    """*append the telluric-correction QCs to a QC table*

    ``TELL CORR`` (T/F) goes to the FITS header. An applied correction also adds, to the QC table only,
    ``TELL CORR PX`` and ``TELL CORR PX ERR`` (the pixel offset), ``TELL CORR ERR`` (the systematic error, nm, which
    becomes ``SPEC_SYE``) and ``TELL CORR <band>`` (the shift removed at each band, nm).

    **Key Arguments:**

    - ``qcTable`` -- the QC table to append to (not mutated)
    - ``correction`` -- the applied ``telluric_correction``, or *None* when nothing was applied
    - ``recipeName`` -- the recipe name to record against the rows
    - ``dateObs`` -- the observation date (UTC)
    - ``reductionDateUtc`` -- the reduction date (UTC)

    **Return:**

    - ``qcTable`` -- a new QC table with the rows appended
    """
    from soxspipe.commonutils.toolkit import append_qc

    def add(table: pd.DataFrame, row: tuple[str, Any, str, str | None, bool]) -> pd.DataFrame:
        name, value, comment, unit, toHeader = row
        return append_qc(
            table,
            recipeName=recipeName,
            qcName=name,
            qcValue=value,
            qcComment=comment,
            obsDateUtc=dateObs,
            reductionDateUtc=reductionDateUtc,
            qcUnit=unit,
            toHeader=toHeader,
        )

    qcTable = add(
        qcTable, (TELL_CORR_QC, correction is not None, "Telluric-line shift applied to wavelengths", None, True)
    )
    if correction is None:
        return qcTable
    for row in _correction_table_rows(correction):
        qcTable = add(qcTable, row)
    return qcTable


def _correction_table_rows(correction: telluric_correction) -> list[tuple[str, Any, str, str | None, bool]]:
    """*the table-only QC rows (name, value, comment, unit, to header) of an applied correction*"""
    rows = [
        ("TELL CORR PX", round(correction.offsetPx, PX_DECIMALS), "Pixel offset removed", "px", False),
        (
            "TELL CORR PX ERR",
            round(correction.offsetErrorPx, PX_DECIMALS),
            "Error of the pixel offset, line-list floor included",
            "px",
            False,
        ),
        (
            TELL_CORR_ERROR_QC,
            round(correction.errorNm, NM_DECIMALS),
            "Systematic error of the corrected wavelengths",
            "nm",
            False,
        ),
    ]
    rows += [
        (f"TELL CORR {band}", round(shiftNm, NM_DECIMALS), "Wavelength shift removed in the band", "nm", False)
        for band, shiftNm in correction.bandShiftsNm.items()
    ]
    return rows


def telluric_correction_summary(correction: telluric_correction) -> str:
    """*one log line with the applied pixel offset and its error*

    **Key Arguments:**

    - ``correction`` -- the applied ``telluric_correction``

    **Return:**

    - ``summary`` -- the text to log
    """
    shifts = ", ".join(f"{band} {shiftNm * 10.0:+0.2f} A" for band, shiftNm in correction.bandShiftsNm.items())
    return (
        f"\tTelluric-line shift applied: {correction.offsetPx:+0.2f} px (± {correction.offsetErrorPx:0.2f}) "
        f"removed from every order ({shifts})"
    )
