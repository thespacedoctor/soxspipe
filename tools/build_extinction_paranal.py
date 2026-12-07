#!/usr/bin/env python
"""*build the X-Shooter Paranal extinction file that soxspipe ships as `extinction_paranal.fits`*

This is a developer tool for DY-2673. It is not part of a reduction and not in the soxspipe command line. It reads the
ESO `ATMOS_EXT_UVB` table, converts it to the layout of `extinction_lasilla.fits` and writes the result.

**Usage**

Run it with the `soxspipe` environment interpreter from the root of the repository. The source is the ESO table that
the shipped file was built from, `M.SHOOT.2019-04-04T09:50:26.620.fits` (`ORIGFILE` `XS_GEXT_091001B_UVB.fits`) of the
X-Shooter robustness dataset. Read the source only: the tool never writes to it.

```bash
~/anaconda/envs/soxspipe/bin/python tools/build_extinction_paranal.py \\
    --source /Volumes/SOXS/xshooter/objects/xsh_6_robustness_test_objects/M.SHOOT.2019-04-04T09:50:26.620.fits \\
    --out soxspipe/resources/static_calibrations/xsh/extinction_paranal.fits
```

Rerun with the same source and the unchanged `extinction_lasilla.fits` template to reproduce the shipped file. The tool
reads the template from `soxspipe/resources/static_calibrations/xsh/extinction_lasilla.fits` unless you give
`--template`.

**What it does**

1. Reads `LAMBDA` (nm) and `EXTINCTION` (mag/airmass) of the source. The source steps 0.01 nm.
2. Resamples the curve by linear interpolation onto every whole Angstrom inside the source range. `WAVE` is an
   integer in Angstrom, as in the La Silla file. The resampling error is below 5e-4 mag/airmass.
3. Copies the primary HDU and its VOTable description from the template, with the table name and the row count
   changed, and writes the `WAVE` and `MAG_AIRMASS` columns.
4. Records the source in the table header: its `PRO.CATG`, `ORIGFILE`, `ARCFILE`, file MD5, table `CHECKSUM` and
   `DATAMD5`, and ESO's own note about where the column came from.

The wavelengths are not shifted. The ESO table does not say whether they are in air or vacuum.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path
from typing import Any

REPOSITORY = Path(__file__).resolve().parents[1]
XSH_STATIC_DIR = REPOSITORY / "soxspipe" / "resources" / "static_calibrations" / "xsh"
DEFAULT_TEMPLATE = XSH_STATIC_DIR / "extinction_lasilla.fits"
DEFAULT_OUT = XSH_STATIC_DIR / "extinction_paranal.fits"
TEMPLATE_TABLE_NAME = "extinction_lasilla.csv"
TEMPLATE_ROW_COUNT = 'nrows="40"'
TEMPLATE_STIL_LINES = (
    " !  VOTable written by STIL version 4.2 (uk.ac.starlink.votable.VOTableWriter)\n !  at 2025-02-05T14:47:04\n"
)
VOTABLE_NOTE = " !  VOTable description in the layout of extinction_lasilla.fits (DY-2673)\n"
NM_TO_ANGSTROM = 10
HISTORY_LINES = (
    "ESO X-Shooter Paranal extinction, xsh_paranal_extinct_model_uvb",
    "LAMBDA in nm resampled linearly to whole Angstrom as WAVE",
    "EXTINCTION kept in mag/airmass as MAG_AIRMASS",
    "Wavelengths as ESO gives them, air or vacuum not stated",
    "ESO note: the column is LA_SILLA of xsh_aerosol_par_interp_uvb.fits",
    "ESO ships it as xsh_paranal_extinct_model_*, PRO CATG ATMOS_EXT_*",
)


def parse_arguments(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """*read the command line*

    **Key Arguments:**

    - ``argv`` -- the arguments. Default *None*, which reads ``sys.argv``

    **Return:**

    - ``args`` -- the parsed arguments. A missing ``--source`` stops the tool with a usage message
    """
    parser = argparse.ArgumentParser(description="Build the X-Shooter Paranal extinction file extinction_paranal.fits.")
    parser.add_argument("--source", required=True, help="the ESO ATMOS_EXT_UVB table to read (not modified)")
    parser.add_argument("--out", default=str(DEFAULT_OUT), help="the FITS file to write")
    parser.add_argument("--template", default=str(DEFAULT_TEMPLATE), help="the La Silla file whose layout is copied")
    return parser.parse_args(argv)


def replace_once(text: str, target: str, replacement: str) -> str:
    """*replace a string that must be in the text, so a changed template fails here and not later*

    **Key Arguments:**

    - ``text`` -- the text to change
    - ``target`` -- the string to replace
    - ``replacement`` -- the string to put in its place

    **Return:**

    - ``text`` -- the changed text

    **Raises:**

    - ``ValueError`` -- if ``target`` is not in ``text``
    """
    if target not in text:
        raise ValueError(f"the template VOTable has no {target!r}, so it has changed: check the tool before a rebuild")
    return text.replace(target, replacement)


def build_votable(template: str, rowCount: int, tableName: str) -> str:
    """*the VOTable description of the new file, made from the one in the La Silla template*

    **Key Arguments:**

    - ``template`` -- the VOTable text of the La Silla file
    - ``rowCount`` -- the number of rows of the new table
    - ``tableName`` -- the table name of the new file, for example ``extinction_paranal.csv``

    **Return:**

    - ``votable`` -- the VOTable text of the new file

    **Raises:**

    - ``ValueError`` -- if the template lacks a string that the tool replaces
    """
    votable = replace_once(template, TEMPLATE_TABLE_NAME, tableName)
    votable = replace_once(votable, TEMPLATE_ROW_COUNT, f'nrows="{rowCount}"')
    return replace_once(votable, TEMPLATE_STIL_LINES, VOTABLE_NOTE)


def read_source(sourcePath: str) -> dict[str, Any]:
    """*read the ESO table and the cards that identify it*

    **Key Arguments:**

    - ``sourcePath`` -- the path of the ESO ``ATMOS_EXT_UVB`` file

    **Return:**

    - ``source`` -- ``waveAngstrom`` and ``magPerAirmass`` (arrays), and the cards ``origFile``, ``arcFile``,
      ``fileMd5``, ``tableChecksum`` and ``dataMd5``
    """
    import hashlib

    from astropy.io import fits

    fileMd5 = hashlib.md5(Path(sourcePath).read_bytes(), usedforsecurity=False).hexdigest()
    with fits.open(sourcePath) as hdus:
        primaryHeader = hdus[0].header
        return {
            "waveAngstrom": hdus[1].data["LAMBDA"].astype(float) * NM_TO_ANGSTROM,
            "magPerAirmass": hdus[1].data["EXTINCTION"].astype(float),
            "origFile": primaryHeader["ORIGFILE"],
            "arcFile": primaryHeader["ARCFILE"],
            "dataMd5": primaryHeader["DATAMD5"],
            "tableChecksum": hdus[1].header["CHECKSUM"],
            "fileMd5": fileMd5,
        }


def build_hdulist(source: dict[str, Any], templatePath: str, tableName: str) -> Any:
    """*the new file: the template layout holding the source curve on a whole-Angstrom grid*

    **Key Arguments:**

    - ``source`` -- the table and its identifying cards (``read_source``)
    - ``templatePath`` -- the path of the La Silla file whose primary HDU and VOTable are copied
    - ``tableName`` -- the name of the new table

    **Return:**

    - ``hdulist`` -- the primary HDU and the table HDU
    """
    import numpy as np
    from astropy.io import fits

    grid = np.arange(np.ceil(source["waveAngstrom"][0]), np.floor(source["waveAngstrom"][-1]) + 1)
    resampled = np.interp(grid, source["waveAngstrom"], source["magPerAirmass"])

    with fits.open(templatePath) as template:
        templateVotable = template[0].data.tobytes().decode()
        templateHeader = template[0].header.copy()
    votable = build_votable(templateVotable, rowCount=grid.size, tableName=tableName)

    primary = fits.PrimaryHDU(np.frombuffer(votable.encode(), dtype=np.uint8), header=templateHeader)
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="WAVE", format="I", array=grid.astype(">i2")),
            fits.Column(name="MAG_AIRMASS", format="E", array=resampled.astype(">f4")),
        ]
    )
    header = table.header
    header["EXTNAME"] = (tableName, "table name")
    header["HIERARCH ESO PRO CATG"] = ("ATMOS_EXT_UVB", "ESO PRO CATG of the source")
    header["ORIGFILE"] = (source["origFile"], "Original file name of the source")
    header["ARCFILE"] = (source["arcFile"], "ESO archive name")
    header["SRCMD5"] = (source["fileMd5"], "MD5 of the source file")
    header["SRCCHKSM"] = (source["tableChecksum"], "CHECKSUM of the source table HDU")
    header["SRCDMD5"] = (source["dataMd5"], "DATAMD5 of the source file")
    for line in HISTORY_LINES:
        header["HISTORY"] = line
    return fits.HDUList([primary, table])


def main(argv: Sequence[str] | None = None) -> int:
    """*build the Paranal extinction file and print where it went*

    **Key Arguments:**

    - ``argv`` -- the arguments. Default *None*, which reads ``sys.argv``

    **Return:**

    - ``status`` -- 0
    """
    args = parse_arguments(argv)
    out = Path(args.out)
    hdulist = build_hdulist(read_source(args.source), args.template, tableName=out.stem + ".csv")
    hdulist.writeto(out, overwrite=True)
    print(f"wrote {len(hdulist[1].data)} rows to {out} ({out.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
