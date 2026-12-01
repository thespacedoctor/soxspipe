#!/usr/bin/env python
"""
*Read a ``soxs-join`` SOF and load the merged spectrum of each arm, with the reasons an arm counts as failed*

A failed arm is one with a missing or ``_FAILED`` merged spectrum, a spectrum that cannot be read, a missing mandatory
card or no grid step (DY-2336). ``join_arm_status`` adds the verdicts that only the workspace database holds, a failed
SOF and a failing quality-control verdict. A failed arm is a value (``loaded_arm`` with a ``reason``), not an error, so
the recipe can plan the join again with the arm that is left.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import codecs
import os
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.join_sofs import MERGED_SPECTRUM_CATGS
from soxspipe.commonutils.join_spectra import arm_spectrum
from soxspipe.commonutils.log_wavelength_grid import grid_step_kms
from soxspipe.commonutils.response_basis import dispersion_binning
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX
from soxspipe.commonutils.workspace_paths import path_under_root

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping

    from astropy.io.fits import Header

# THE TAG OF EACH MERGED SPECTRUM IN A JOIN SOF, `SCI_SLIT_FLUX_<ARM>`
ARM_BY_TAG = {catg: catg.rsplit("_", 1)[-1] for catg in MERGED_SPECTRUM_CATGS}

# THE CARDS EACH ARM MUST CARRY FOR THE PHASE 3 PRODUCT. THE OTHER MANDATORY CARDS ARE SET WHEN THE PRODUCT IS BUILT.
ARM_MANDATORY_CARDS = (
    "TELESCOP",
    "INSTRUME",
    "OBJECT",
    "RA",
    "DEC",
    "RADESYS",
    "PROG_ID",
    "OBID1",
    "EXPTIME",
    "TEXPTIME",
    "MJD-OBS",
    "MJD-END",
    "NCOMBINE",
    "PROV1",
    "SPECSYS",
    "FLUXCAL",
    "SPEC_RES",
    "ESO OBS ID",
    "ESO TPL START",
)

SOF_COMMENT = "#"
SPECTRUM_HDU = 1


class JoinInputError(ValueError):
    """*the join SOF cannot be read as a join SOF, so the recipe fails the SOF*"""


@dataclass(frozen=True)
class sof_entry:
    """*one merged spectrum that a join SOF lists*

    **Key Arguments:**

    - ``path`` -- the path of the merged spectrum, under the workspace root
    - ``arm`` -- ``VIS`` or ``NIR``
    """

    path: str
    arm: str


@dataclass(frozen=True)
class loaded_arm:
    """*the merged spectrum of one arm, or the reason it cannot be used*

    **Key Arguments:**

    - ``arm`` -- ``VIS`` or ``NIR``
    - ``path`` -- the path of the merged spectrum
    - ``spectrum`` -- the ``arm_spectrum``, or *None* for a failed arm
    - ``header`` -- the primary header of the merged spectrum, or *None* when the file cannot be read
    - ``reason`` -- why the arm failed, or *None* for a good arm
    """

    arm: str
    path: str
    spectrum: arm_spectrum | None = None
    header: Header | None = None
    reason: str | None = None


def _sof_lines(sofPath: str | os.PathLike[str]) -> list[str]:
    """*the lines of a SOF file that are not blank or comments*"""
    # KEEP codecs.open: UNLIKE open() IT DOES NOT TRANSLATE CRLF LINE ENDINGS
    with codecs.open(str(sofPath), encoding="utf-8", mode="r") as readFile:
        lines = readFile.read().split("\n")
    return [line.strip() for line in lines if line.strip() and not line.startswith(SOF_COMMENT)]


def read_join_sof(sofPath: str | os.PathLike[str], rootDir: str, session: str | None) -> list[sof_entry]:
    """*read the merged spectra that a join SOF lists*

    A file that is not there is not an error here: the arm is a failed arm when it is loaded.

    **Key Arguments:**

    - ``sofPath`` -- the join SOF
    - ``rootDir`` -- the workspace root, which the relative paths of the SOF belong to
    - ``session`` -- the name of the session, whose ``reduced`` folder holds the products, or *None* for none

    **Return:**

    - ``entries`` -- one ``sof_entry`` for each line, in the order of the file

    **Raises:**

    - ``JoinInputError`` -- if the SOF lists no spectrum, a line has no known tag, or an arm is listed twice

    **Usage:**

    ```python
    entries = read_join_sof(self.inputFrames, self.workspaceRootPath, self.currentSession)
    ```
    """
    entries: list[sof_entry] = []
    for line in _sof_lines(sofPath):
        columns = line.rsplit(maxsplit=1)
        arm = ARM_BY_TAG.get(columns[1]) if len(columns) == 2 else None
        if arm is None:
            raise JoinInputError(
                f"The join SOF line {line!r} needs a path and one of the tags {', '.join(ARM_BY_TAG)}."
            )
        if arm in [entry.arm for entry in entries]:
            raise JoinInputError(f"The join SOF lists the {arm} spectrum twice.")
        path = os.path.expanduser(columns[0])
        if session:
            path = path.replace("./reduced", f"./sessions/{session}/reduced")
        entries.append(sof_entry(path_under_root(path, rootDir), arm))
    if not entries:
        raise JoinInputError("The join SOF lists no merged spectrum.")
    return entries


def _failed(entry: sof_entry, reason: str, header: Header | None = None) -> loaded_arm:
    return loaded_arm(entry.arm, entry.path, header=header, reason=reason)


def _read_spectrum(entry: sof_entry) -> tuple[Header, Any]:
    """*read the primary header and the table of a merged spectrum*"""
    from astropy.io import fits
    from astropy.table import Table

    with fits.open(entry.path) as hdus:
        header = hdus[0].header.copy()
    return header, Table.read(entry.path, hdu=SPECTRUM_HDU).to_pandas()


def load_arm(entry: sof_entry, detectorParams: Mapping[str, Mapping[str, Any]], kw: Callable[[str], str]) -> loaded_arm:
    """*load the merged spectrum of one arm, or say why the arm failed*

    **Key Arguments:**

    - ``entry`` -- the ``sof_entry`` of the arm
    - ``detectorParams`` -- the detector parameters of each arm (``VIS`` and ``NIR``), which hold the grid step
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``)

    **Return:**

    - ``arm`` -- the ``loaded_arm``. Its ``reason`` says why the arm failed: the spectrum is missing or renamed
      ``_FAILED``, the file cannot be read, a mandatory card is missing, or the binning or exposure time gives no grid
      step or exposure

    **Usage:**

    ```python
    arms = [load_arm(entry, self.detectorParamsByArm, self.kw) for entry in entries]
    ```
    """
    if not os.path.isfile(entry.path):
        return _failed(entry, f"The {entry.arm} merged spectrum {entry.path!r} was not found.")
    if os.path.splitext(entry.path)[0].endswith(FAILED_SUFFIX):
        return _failed(entry, f"The {entry.arm} merged spectrum is a failed product ({FAILED_SUFFIX}).")
    try:
        header, spectrum = _read_spectrum(entry)
    except (OSError, ValueError, IndexError, KeyError) as error:
        return _failed(entry, f"The {entry.arm} merged spectrum cannot be read: {error}")
    missing = [card for card in ARM_MANDATORY_CARDS if header.get(card) is None]
    if missing:
        return _failed(
            entry, f"The {entry.arm} merged spectrum lacks the mandatory card(s) {', '.join(missing)}.", header
        )
    try:
        stepKms = grid_step_kms(detectorParams[entry.arm], dispersion_binning(header, entry.arm, kw))
        exposureS = float(header["EXPTIME"])
    except (KeyError, ValueError) as error:
        return _failed(
            entry, f"The {entry.arm} merged spectrum has no grid step or exposure time (binning): {error}", header
        )
    good = arm_spectrum(spectrum, entry.arm, stepKms, exposureS, header["FLUXCAL"])
    return loaded_arm(entry.arm, entry.path, spectrum=good, header=header)
