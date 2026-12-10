"""*tests for the developer tool that runs fitsverify over the FITS products of a workspace (DY-2080)*

CI has no ``fitsverify`` binary, so these tests feed the parser captured ``fitsverify`` output and drive the command
line through a fake runner. No test calls the real binary.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from tests.unit._tools_loader import load_tool

pytestmark = pytest.mark.unit

fitsverify_products = load_tool("fitsverify_products")

CLEAN_FILE_OUTPUT = """
              fitsverify 4.22 (CFITSIO V4.7.0)
              --------------------------------


File: /ws/reduced/clean.fits

1 Header-Data Units in this file.

=================== HDU 1: Primary Array ===================

 6 header keywords

**** Verification found 0 warning(s) and 0 error(s). ****
"""

# CAPTURED FROM fitsverify 4.22 (CFITSIO 4.7.0), WITH ITS TRAILING SPACES, AND ONLY THE FILE PATH CHANGED
WARNING_FILE_OUTPUT = (Path(__file__).parent / "data" / "fitsverify_4_22_long_string_warning.txt").read_text()

FATAL_FILE_OUTPUT = """
File: /ws/reduced/broken.fits
*** Error:   (from CFITSIO error stack:)
             failed to find or open the following file: (ffopen)
             /ws/reduced/broken.fits

**** Abort Verification: Fatal Error. ****
"""


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"")
    return path


def test_a_clean_file_has_no_warnings_errors_or_messages() -> None:
    # ACT
    reports = fitsverify_products.parse_fitsverify_output(CLEAN_FILE_OUTPUT)

    # ASSERT
    assert reports == [fitsverify_products.file_report("/ws/reduced/clean.fits", 0, 0, ())]
    assert reports[0].is_clean


def test_a_warning_keeps_its_hdu_and_its_continuation_lines() -> None:
    # ACT
    reports = fitsverify_products.parse_fitsverify_output(WARNING_FILE_OUTPUT)

    # ASSERT
    assert len(reports) == 1
    report = reports[0]
    assert (report.path, report.warnings, report.errors) == ("/ws/reduced/warned.fits", 1, 0)
    assert report.messages == (
        "HDU 2: Warning: The OGIP long string keyword convention is used without the recommended LONGSTRN keyword. "
        "(HEASARC Convention)",
    )
    assert not report.is_clean


def test_a_file_fitsverify_cannot_open_counts_as_one_error() -> None:
    # ACT
    reports = fitsverify_products.parse_fitsverify_output(FATAL_FILE_OUTPUT)

    # ASSERT
    assert len(reports) == 1
    assert (reports[0].warnings, reports[0].errors) == (0, 1)
    assert reports[0].messages[0].startswith("Error: (from CFITSIO error stack:) failed to find or open")


def test_the_reports_of_several_files_come_back_in_output_order() -> None:
    # ACT
    reports = fitsverify_products.parse_fitsverify_output(CLEAN_FILE_OUTPUT + WARNING_FILE_OUTPUT + FATAL_FILE_OUTPUT)

    # ASSERT
    assert [report.path for report in reports] == [
        "/ws/reduced/clean.fits",
        "/ws/reduced/warned.fits",
        "/ws/reduced/broken.fits",
    ]


def test_a_workspace_is_scanned_in_its_reduced_and_qc_folders_only(tmp_path: Path) -> None:
    # ARRANGE
    product = _touch(tmp_path / "reduced" / "2026-01-01" / "soxs-mbias" / "MBIAS.fits")
    qcTable = _touch(tmp_path / "qc" / "2026-01-01" / "soxs-mbias" / "LINES.fits")
    _touch(tmp_path / "raw" / "2026-01-01" / "RAW.fits")
    _touch(tmp_path / "tmp" / "intermediate.fits")
    _touch(tmp_path / "reduced" / "2026-01-01" / "soxs-mbias" / "MBIAS.pdf")

    # ACT
    found = fitsverify_products.find_product_files(tmp_path)

    # ASSERT
    assert found == sorted([product, qcTable])


def test_a_folder_that_is_not_a_workspace_is_scanned_whole_except_raw_folders(tmp_path: Path) -> None:
    # ARRANGE
    product = _touch(tmp_path / "out" / "product.fits")
    _touch(tmp_path / "out" / "raw" / "frame.fits")

    # ACT
    found = fitsverify_products.find_product_files(tmp_path)

    # ASSERT
    assert found == [product]


def test_a_file_reached_twice_through_a_link_is_checked_once(tmp_path: Path) -> None:
    # ARRANGE
    product = _touch(tmp_path / "sessions" / "base" / "reduced" / "product.fits")
    (tmp_path / "reduced").symlink_to(tmp_path / "sessions" / "base" / "reduced")
    (tmp_path / "qc").symlink_to(tmp_path / "sessions" / "base" / "reduced")

    # ACT
    found = fitsverify_products.find_product_files(tmp_path)

    # ASSERT
    assert len(found) == 1
    assert found[0].resolve() == product.resolve()


def test_the_runner_checks_files_in_chunks_and_keeps_their_order(tmp_path: Path) -> None:
    # ARRANGE
    paths = [tmp_path / f"file_{index}.fits" for index in range(5)]
    calls: list[list[str]] = []

    def fake_run(command: list[str]) -> str:
        calls.append(command)
        return "".join(
            f"File: {name}\n**** Verification found 0 warning(s) and 0 error(s). ****\n" for name in command[1:]
        )

    # ACT
    reports = fitsverify_products.run_fitsverify(paths, "fitsverify", chunkSize=2, runCommand=fake_run)

    # ASSERT
    assert [len(call) - 1 for call in calls] == [2, 2, 1]
    assert [report.path for report in reports] == [str(path) for path in paths]


def test_the_runner_refuses_output_that_does_not_cover_every_file(tmp_path: Path) -> None:
    # ARRANGE
    paths = [tmp_path / "a.fits", tmp_path / "b.fits"]

    # ACT / ASSERT
    with pytest.raises(RuntimeError, match="2 files"):
        fitsverify_products.run_fitsverify(paths, "fitsverify", runCommand=lambda command: CLEAN_FILE_OUTPUT)


def test_the_command_line_exits_1_and_lists_each_file_with_a_warning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    clean = _touch(tmp_path / "reduced" / "clean.fits")
    warned = _touch(tmp_path / "reduced" / "warned.fits")

    def fake_run(command: list[str]) -> str:
        return CLEAN_FILE_OUTPUT.replace("/ws/reduced/clean.fits", str(clean)) + WARNING_FILE_OUTPUT.replace(
            "/ws/reduced/warned.fits", str(warned)
        )

    monkeypatch.setattr(fitsverify_products, "_run_command", fake_run)

    # ACT
    status = fitsverify_products.main([str(tmp_path), "--fitsverify", "fitsverify"])

    # ASSERT
    output = capsys.readouterr().out
    assert status == 1
    assert "reduced/warned.fits: 1 warning(s), 0 error(s)" in output
    assert "HDU 2: Warning: The OGIP long string" in output
    assert "reduced/clean.fits" not in output
    assert "2 files checked, 1 with warnings or errors" in output


def test_the_command_line_exits_0_when_every_file_is_clean(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    clean = _touch(tmp_path / "reduced" / "clean.fits")
    monkeypatch.setattr(
        fitsverify_products,
        "_run_command",
        lambda command: CLEAN_FILE_OUTPUT.replace("/ws/reduced/clean.fits", str(clean)),
    )

    # ACT
    status = fitsverify_products.main([str(tmp_path), "--fitsverify", "fitsverify"])

    # ASSERT
    assert status == 0
    assert "1 files checked, 0 with warnings or errors" in capsys.readouterr().out


def test_the_command_line_exits_2_when_the_binary_is_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    _touch(tmp_path / "reduced" / "clean.fits")
    monkeypatch.setattr(fitsverify_products.shutil, "which", lambda name: None)

    # ACT
    status = fitsverify_products.main([str(tmp_path)])

    # ASSERT
    assert status == 2
    assert "fitsverify was not found" in capsys.readouterr().err


def test_the_command_line_exits_2_when_there_is_nothing_to_check(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ACT
    status = fitsverify_products.main([str(tmp_path), "--fitsverify", "fitsverify"])

    # ASSERT
    assert status == 2
    assert "no FITS products" in capsys.readouterr().err


def test_the_command_line_exits_2_when_the_folder_does_not_exist(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ACT
    status = fitsverify_products.main([str(tmp_path / "missing"), "--fitsverify", "fitsverify"])

    # ASSERT
    assert status == 2
    assert "is not a folder" in capsys.readouterr().err


def test_a_block_with_no_verdict_is_refused() -> None:
    # ACT / ASSERT
    with pytest.raises(RuntimeError, match="no verdict for /ws/reduced/cut.fits"):
        fitsverify_products.parse_fitsverify_output("File: /ws/reduced/cut.fits\n\n2 Header-Data Units in this file.\n")


def test_the_command_line_exits_2_when_the_fitsverify_output_cannot_be_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    _touch(tmp_path / "reduced" / "clean.fits")
    monkeypatch.setattr(fitsverify_products, "_run_command", lambda command: "")

    # ACT
    status = fitsverify_products.main([str(tmp_path), "--fitsverify", "fitsverify"])

    # ASSERT
    assert status == 2
    assert "fitsverify could not be run or read" in capsys.readouterr().err


def test_the_default_command_runner_returns_standard_output_even_when_the_command_exits_nonzero() -> None:
    # ARRANGE
    command = [sys.executable, "-c", "import sys; print('File: x'); sys.exit(3)"]

    # ACT
    output = fitsverify_products._run_command(command)

    # ASSERT
    assert output == "File: x\n"


def test_the_runner_refuses_output_that_reports_the_files_in_another_order(tmp_path: Path) -> None:
    # ARRANGE
    paths = [tmp_path / "a.fits", tmp_path / "b.fits"]

    def reversed_run(command: list[str]) -> str:
        return "".join(
            f"File: {name}\n**** Verification found 0 warning(s) and 0 error(s). ****\n" for name in command[:0:-1]
        )

    # ACT / ASSERT
    with pytest.raises(RuntimeError, match="where .*a.fits was expected"):
        fitsverify_products.run_fitsverify(paths, "fitsverify", runCommand=reversed_run)


def test_a_link_back_to_a_parent_folder_does_not_loop(tmp_path: Path) -> None:
    # ARRANGE
    product = _touch(tmp_path / "reduced" / "night" / "product.fits")
    (tmp_path / "reduced" / "night" / "loop").symlink_to(tmp_path / "reduced")

    # ACT
    found = fitsverify_products.find_product_files(tmp_path)

    # ASSERT
    assert found == [product]
