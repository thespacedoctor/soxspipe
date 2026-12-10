#!/usr/bin/env python
"""*run fitsverify over the FITS products of a soxspipe workspace and fail on any warning or error*

Every FITS file the pipeline writes should pass ``fitsverify`` (HEASARC) with no warnings and no errors (DY-2080).
This tool is for developers. CI does not run it, because ``fitsverify`` is an external binary.

The tool checks the ``*.fits`` files under the ``reduced`` and ``qc`` folders of a workspace. A folder that has
neither, such as the output folder of a single-SOF run, is checked whole. Folders named ``raw``, and links to them, are
always skipped, since raw frames are not pipeline products. A file reached twice through a link is checked once.

**Usage:**

```bash
python tools/fitsverify_products.py /path/to/workspace
python tools/fitsverify_products.py /path/to/workspace --fitsverify /opt/homebrew/bin/fitsverify
```

Each file with a warning or an error is printed with its messages, then one summary line. Exit status is 0 when
every file is clean, 1 when any file has a warning or an error, and 2 when the tool cannot run (no ``fitsverify``
binary, no such folder, no FITS products, a fitsverify call that fails or runs too long, or output it cannot
read).
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import NamedTuple

# THE WORKSPACE FOLDERS THAT HOLD PIPELINE PRODUCTS
WORKSPACE_PRODUCT_FOLDERS = ("reduced", "qc")

# FOLDERS THAT NEVER HOLD PIPELINE PRODUCTS
SKIPPED_FOLDERS = frozenset({"raw"})

# FILES PER fitsverify CALL, SO A LARGE WORKSPACE DOES NOT EXCEED THE COMMAND-LINE LENGTH LIMIT
DEFAULT_CHUNK_SIZE = 100

# SECONDS BEFORE A fitsverify CALL IS GIVEN UP, SO A HUNG BINARY CANNOT STALL THE CHECK FOR EVER
FITSVERIFY_TIMEOUT_SECONDS = 600

FILE_LINE = re.compile(r"^File: (?P<path>.+?)\s*$")
HDU_LINE = re.compile(r"^=+ HDU (?P<number>\d+):")
MESSAGE_LINE = re.compile(r"^\*\*\* (?P<kind>Warning|Error):\s*(?P<text>.*)$")
SUMMARY_LINE = re.compile(r"^\*\*\*\* Verification found (?P<warnings>\d+) warning\(s\) and (?P<errors>\d+) error\(s\)")
FATAL_LINE = "**** Abort Verification: Fatal Error. ****"


class file_report(NamedTuple):
    """*the fitsverify result for one file*"""

    path: str
    warnings: int
    errors: int
    messages: tuple[str, ...]

    @property
    def is_clean(self) -> bool:
        """*True when fitsverify found no warning and no error*"""
        return self.warnings == 0 and self.errors == 0


class _file_parser:
    """*collect the messages and counts of one file's block of fitsverify output*"""

    def __init__(self, path: str) -> None:
        self.path = path
        self.hdu: str | None = None
        self.messages: list[str] = []
        self.current: list[str] | None = None
        self.errorMessages = 0
        self.counts: tuple[int, int] | None = None

    def _close_message(self) -> None:
        if self.current is not None:
            text = " ".join(" ".join(self.current).split())
            self.messages.append(f"HDU {self.hdu}: {text}" if self.hdu else text)
            self.current = None

    def feed(self, line: str) -> None:
        """*read one line of the file's block*"""
        if self.current is not None and line.strip() and line[:1].isspace():
            self.current.append(line.strip())
            return
        self._close_message()

        hduMatch = HDU_LINE.match(line)
        messageMatch = MESSAGE_LINE.match(line)
        summaryMatch = SUMMARY_LINE.match(line)
        if hduMatch:
            self.hdu = hduMatch.group("number")
        elif messageMatch:
            kind = messageMatch.group("kind")
            if kind == "Error":
                self.errorMessages += 1
            self.current = [f"{kind}: {messageMatch.group('text')}"]
        elif summaryMatch:
            self.counts = (int(summaryMatch.group("warnings")), int(summaryMatch.group("errors")))
        elif line.strip() == FATAL_LINE:
            # A FATAL ERROR ENDS THE BLOCK WITH NO SUMMARY LINE
            self.counts = (0, max(1, self.errorMessages))

    def report(self) -> file_report:
        """*the report of the file, read so far*"""
        self._close_message()
        if self.counts is None:
            raise RuntimeError(f"fitsverify gave no verdict for {self.path}")
        return file_report(self.path, self.counts[0], self.counts[1], tuple(self.messages))


def parse_fitsverify_output(text: str) -> list[file_report]:
    """*read the output of one fitsverify call into one report per file*

    **Key Arguments:**

    - ``text`` -- the standard output of ``fitsverify file ...``, run without ``-q``

    **Return:**

    - ``reports`` -- one report per ``File:`` block, in output order. Each message keeps its continuation lines,
      joined on one line, and is prefixed with its HDU number when it belongs to an HDU. A file that fitsverify
      could not open counts as one error. A block with no verdict raises ``RuntimeError``
    """
    reports = []
    parser: _file_parser | None = None
    for line in text.splitlines():
        fileMatch = FILE_LINE.match(line)
        if fileMatch:
            if parser is not None:
                reports.append(parser.report())
            parser = _file_parser(fileMatch.group("path"))
        elif parser is not None:
            parser.feed(line)
    if parser is not None:
        reports.append(parser.report())
    return reports


def find_product_files(folder: Path) -> list[Path]:
    """*list the FITS products to check under a workspace or another folder*

    **Key Arguments:**

    - ``folder`` -- a workspace, or any folder of products

    **Return:**

    - ``paths`` -- the ``*.fits`` files under the workspace's ``reduced`` and ``qc`` folders, or under ``folder``
      itself when it has neither. Links are followed. A folder named ``raw``, or a link to one, is skipped, and
      so is ``folder`` itself when it is one. A file reached twice is listed once. Sorted by path
    """
    roots = [folder / name for name in WORKSPACE_PRODUCT_FOLDERS if (folder / name).is_dir()] or [folder]
    found: dict[str, Path] = {}
    visitedFolders: set[str] = set()
    for root in roots:
        for directory, subfolders, files in os.walk(root, followlinks=True):
            # A LINK BACK TO A FOLDER ALREADY WALKED WOULD OTHERWISE LOOP FOR EVER
            realFolder = os.path.realpath(directory)
            if realFolder in visitedFolders:
                subfolders[:] = []
                continue
            visitedFolders.add(realFolder)
            # A RAW FOLDER IS SKIPPED BY ITS OWN NAME OR BY THE NAME OF THE FOLDER A LINK POINTS AT
            if {os.path.basename(directory), os.path.basename(realFolder)} & SKIPPED_FOLDERS:
                subfolders[:] = []
                continue
            for name in files:
                if name.endswith(".fits"):
                    path = Path(directory) / name
                    found.setdefault(os.path.realpath(path), path)
    return sorted(found.values())


def _run_command(command: list[str]) -> str:
    """*run a command and return its standard output. fitsverify exits nonzero when it finds a problem*

    A command that prints nothing and exits nonzero, or that outlasts ``FITSVERIFY_TIMEOUT_SECONDS``, raises
    ``RuntimeError``. Bytes that are not valid text are replaced, not fatal.
    """
    try:
        # THE COMMAND IS THE fitsverify BINARY AND FILE PATHS, PASSED AS A LIST WITH NO SHELL
        result = subprocess.run(  # noqa: S603
            command,
            capture_output=True,
            text=True,
            errors="replace",
            check=False,
            timeout=FITSVERIFY_TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"fitsverify did not finish within {FITSVERIFY_TIMEOUT_SECONDS} s") from error
    if result.returncode != 0 and not result.stdout.strip():
        raise RuntimeError(f"fitsverify gave no output and exit status {result.returncode}: {result.stderr.strip()}")
    return result.stdout


def _chunks(paths: list[Path], size: int) -> Iterable[list[Path]]:
    for start in range(0, len(paths), size):
        yield paths[start : start + size]


def run_fitsverify(
    paths: list[Path],
    binary: str,
    chunkSize: int = DEFAULT_CHUNK_SIZE,
    runCommand: Callable[[list[str]], str] | None = None,
) -> list[file_report]:
    """*run fitsverify over the files, a chunk at a time*

    **Key Arguments:**

    - ``paths`` -- the files to check
    - ``binary`` -- the ``fitsverify`` executable
    - ``chunkSize`` -- the number of files per call. Default ``DEFAULT_CHUNK_SIZE``
    - ``runCommand`` -- runs one command and returns its standard output. Default *None*, i.e. ``_run_command``

    **Return:**

    - ``reports`` -- one report per file, in the order of ``paths``. Output that does not report every file of a
      call, in the order given, raises ``RuntimeError``
    """
    runCommand = runCommand or _run_command
    reports = []
    for chunk in _chunks(paths, chunkSize):
        chunkReports = parse_fitsverify_output(runCommand([binary, *(str(path) for path in chunk)]))
        if len(chunkReports) != len(chunk):
            raise RuntimeError(f"fitsverify reported {len(chunkReports)} of {len(chunk)} files, starting at {chunk[0]}")
        # fitsverify ECHOES EACH PATH AS GIVEN, SO A REPORT UNDER ANOTHER PATH MEANS THE OUTPUT IS NOT IN INPUT ORDER
        for report, path in zip(chunkReports, chunk, strict=True):
            if report.path != str(path):
                raise RuntimeError(f"fitsverify reported {report.path} where {path} was expected")
        reports.extend(chunkReports)
    return reports


def main(argv: list[str] | None = None) -> int:
    """*run the check from the command line*

    **Key Arguments:**

    - ``argv`` -- the command-line arguments, excluding the program name. Default *None*, i.e. ``sys.argv[1:]``

    **Return:**

    - ``status`` -- 0 when every file is clean, 1 when any file has a warning or an error, 2 when the check cannot run
    """
    parser = argparse.ArgumentParser(description="Run fitsverify over the FITS products of a soxspipe workspace.")
    parser.add_argument("folder", type=Path, help="the workspace, or any folder of products")
    parser.add_argument("--fitsverify", help="the fitsverify executable. Default: the one on PATH")
    arguments = parser.parse_args(argv)

    # AN ABSOLUTE PATH MAKES EVERY FILE OPERAND START WITH "/", SO NO FILE NAME CAN PASS FOR AN OPTION
    folder = arguments.folder.resolve()
    if not folder.is_dir():
        print(f"{arguments.folder} is not a folder", file=sys.stderr)
        return 2
    binary = arguments.fitsverify or shutil.which("fitsverify")
    if not binary:
        print(
            "fitsverify was not found on PATH; install it (e.g. `brew install cfitsio`) or pass --fitsverify",
            file=sys.stderr,
        )
        return 2
    paths = find_product_files(folder)
    if not paths:
        print(f"{folder} holds no FITS products to check", file=sys.stderr)
        return 2

    try:
        reports = run_fitsverify(paths, binary)
    except (OSError, RuntimeError) as error:
        print(f"fitsverify could not be run or read: {error}", file=sys.stderr)
        return 2

    failed = [report for report in reports if not report.is_clean]
    for report in failed:
        print(f"{Path(report.path).relative_to(folder)}: {report.warnings} warning(s), {report.errors} error(s)")
        for message in report.messages:
            print(f"    {message}")
    print(f"{len(reports)} files checked, {len(failed)} with warnings or errors")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
