"""Tests for tools/build_soxs_bad_pixel_maps.py, the developer tool that builds the SOXS bad-pixel maps (DY-1337)."""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.fits_headers import read_ccd
from tests.unit._tools_loader import load_tool

build_tool = load_tool("build_soxs_bad_pixel_maps")

pytestmark = pytest.mark.unit

NIGHT = "2026-01-01"
NIGHT_PAIRS = {"P1": ("a", "b"), "P2": ("c", "d"), "P3": ("e", "f"), "P4": ("g", "h")}


def _header(exptime: float, slitWheelSimulated: bool | str | None = None) -> fits.Header:
    header = fits.Header()
    header["EXPTIME"] = exptime
    if slitWheelSimulated is not None:
        header["HIERARCH ESO INS NISE SWSIM"] = slitWheelSimulated
    return header


@pytest.mark.parametrize(
    ("exptime", "slitWheelSimulated", "expected"),
    [
        (600.0, True, True),
        (600.0, "T", True),
        (60.0, "T", True),
        (59.9, "T", False),
        (600.0, "F", False),
        (60.0, True, True),
        (59.9, True, False),
        (15.0, True, False),
        (600.0, False, False),
        (600.0, None, False),
    ],
)
def test_only_long_darks_with_a_simulated_slit_wheel_are_excluded(
    exptime: float, slitWheelSimulated: bool | str | None, expected: bool
) -> None:
    assert build_tool.is_excluded_dark(_header(exptime, slitWheelSimulated)) is expected


@pytest.mark.parametrize("card", [True, "T"])
def test_the_exclusion_holds_for_the_header_the_pipeline_reads_from_a_file(tmp_path: Path, card: bool | str) -> None:
    """Real SOXS frames store the card as the string 'T', not as a FITS logical."""
    path = tmp_path / "dark.fits"
    fits.PrimaryHDU(np.zeros((4, 4), dtype=np.float32), header=_header(600.0, card)).writeto(path)

    assert build_tool.is_excluded_dark(read_ccd(str(path), hdu=0, unit="adu").header) is True


def test_a_pixel_is_flagged_only_when_both_nights_of_most_measured_periods_flag_it() -> None:
    # ARRANGE: ONE ROW PER PIXEL, ONE COLUMN PER PERIOD (FLAGGED, MEASURED)
    flagged = np.array([[1, 1, 1, 0], [1, 1, 0, 0], [1, 1, 0, 0], [1, 0, 0, 0]], dtype=bool)
    measured = np.array([[1, 1, 1, 1], [1, 1, 1, 1], [1, 1, 1, 0], [1, 0, 0, 0]], dtype=bool)

    # ACT
    result = build_tool.flagged_in_most_periods(list(zip(flagged.T, measured.T, strict=True)))

    # ASSERT: 3 OF 4 YES, 2 OF 4 NO, 2 OF 3 YES, 1 OF 1 NO (MEASURED IN ONE PERIOD ONLY)
    assert result.tolist() == [True, False, True, False]


def test_both_nights_combines_the_nights_of_each_period_with_and() -> None:
    nights = {"a": np.array([True, True]), "b": np.array([True, False])}

    [(flagged, measured)] = build_tool.both_nights({"P1": ("a", "b")}, nights)

    assert flagged.tolist() == [True, False]
    assert measured.tolist() == [True, True]


def _rates(stablePixels: int) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """A reference rate with 10 hot pixels at 0.3 e-/s, of which the first `stablePixels` are hot on every night."""
    reference = np.zeros((20, 20))
    reference[0, :10] = 0.3
    night = np.zeros((20, 20))
    night[0, :stablePixels] = 0.6
    return reference, {name: night for pair in NIGHT_PAIRS.values() for name in pair}


def test_the_ruled_hot_set_is_kept_when_the_stability_gate_passes() -> None:
    reference, nights = _rates(stablePixels=9)

    result = build_tool.select_hot_pixels(reference, nights, NIGHT_PAIRS)

    assert result.gateFraction == pytest.approx(0.9)
    assert result.gatePassed
    assert result.candidateCount == 10
    assert int(result.mask.sum()) == 10


def test_the_fallback_hot_rule_is_used_when_the_stability_gate_fails() -> None:
    reference, nights = _rates(stablePixels=8)

    result = build_tool.select_hot_pixels(reference, nights, NIGHT_PAIRS)

    assert result.gateFraction == pytest.approx(0.8)
    assert not result.gatePassed
    assert np.flatnonzero(result.mask).tolist() == list(range(8))


def test_the_fallback_flags_a_rate_exactly_at_its_threshold() -> None:
    reference, nights = _rates(stablePixels=8)
    nights = {name: np.where(rate > 0, build_tool.NIR_FALLBACK_HOT_RATE, 0.0) for name, rate in nights.items()}

    assert int(build_tool.select_hot_pixels(reference, nights, NIGHT_PAIRS).mask.sum()) == 8


def test_the_gate_measures_a_night_above_its_own_median() -> None:
    """A night whose whole background is raised by 0.2 e-/s does not make every candidate pixel look hot."""
    reference, nights = _rates(stablePixels=0)
    nights = {name: rate + 0.2 for name, rate in nights.items()}

    assert build_tool.select_hot_pixels(reference, nights, NIGHT_PAIRS).gateFraction == 0.0


def test_a_gate_with_no_candidate_pixel_is_refused() -> None:
    _, nights = _rates(stablePixels=1)

    with pytest.raises(ValueError, match="no pixel"):
        build_tool.select_hot_pixels(np.zeros((20, 20)), nights, NIGHT_PAIRS)


def test_a_low_pixel_needs_the_fraction_and_the_significance() -> None:
    response = np.array([0.5, 0.5, 0.75, np.nan])
    noise = np.array([0.05, 0.15, 0.01, 0.01])

    assert build_tool.low_response(response, noise, 0.7).tolist() == [True, False, False, False]


def test_flat_response_finds_a_low_pixel_and_judges_only_inside_the_lit_order() -> None:
    # ARRANGE: AN ORDER 20 PIXELS WIDE ALONG THE SLIT (ROWS), WITH ONE PIXEL AT HALF THE SIGNAL
    flat = np.zeros((40, 30), dtype=np.float32)
    flat[10:30, :] = 5000.0
    flat[20, 15] = 2500.0

    # ACT
    response, noise = build_tool.flat_response(flat, frameCount=5, gain=1.0, slitAxis=0, saturationAdu=3e4)

    # ASSERT
    assert response[20, 15] == pytest.approx(0.5)
    assert response[20, 14] == pytest.approx(1.0)
    assert noise[20, 14] == pytest.approx(1.25 / np.sqrt(25000.0))
    assert np.isnan(response[10:13]).all()
    assert np.isfinite(response[13:27]).all()
    assert np.isnan(response[:10]).all()


@pytest.mark.parametrize("level", [700.0, 3.1e4])
def test_flat_response_does_not_judge_faint_or_saturated_pixels(level: float) -> None:
    flat = np.full((40, 30), level, dtype=np.float32)

    response, _ = build_tool.flat_response(flat, frameCount=5, gain=1.0, slitAxis=0, saturationAdu=3e4)

    assert np.isnan(response).all()


def test_each_pixel_takes_the_response_of_its_least_noisy_group() -> None:
    first = (np.array([0.9, 0.8, np.nan]), np.array([0.1, 0.1, np.nan]))
    second = (np.array([0.7, np.nan, 0.6]), np.array([0.05, np.nan, 0.2]))

    response, noise = build_tool.least_noisy([first, second])

    assert response.tolist() == [0.7, 0.8, 0.6]
    assert noise.tolist() == [0.05, 0.1, 0.2]


@pytest.mark.parametrize(
    ("binx", "biny", "expected"),
    [(1, 1, [(5, 4)]), (2, 1, [(5, 2)]), (2, 2, [(2, 2)])],
)
def test_a_binned_pixel_is_bad_when_any_pixel_under_it_is(
    binx: int, biny: int, expected: list[tuple[int, int]]
) -> None:
    mask = np.zeros((8, 6), dtype=bool)
    mask[5, 4] = True

    binned = build_tool.bin_mask(mask, binx, biny)

    assert binned.shape == (8 // biny, 6 // binx)
    assert [(int(r), int(c)) for r, c in np.argwhere(binned)] == expected


def test_the_written_map_holds_the_mask_the_reasons_and_the_provenance(tmp_path: Path) -> None:
    hot = np.zeros((6, 6), dtype=bool)
    low = np.zeros((6, 6), dtype=bool)
    hot[1, 1] = hot[2, 2] = True
    low[2, 2] = low[3, 3] = True
    out = tmp_path / "map.fits"

    build_tool.write_map(out, hot, low, {"HOT RULE": ("rule text", "why")}, ["night 2026-05-14"], "2026-12-17")

    with fits.open(out) as hdus:
        assert [hdu.name for hdu in hdus] == ["PRIMARY", "REASON"]
        assert hdus[0].data.dtype.kind == "f"
        assert int(hdus[0].data.sum()) == 3
        assert hdus["REASON"].data[[1, 2, 3], [1, 2, 3]].tolist() == [1, 5, 4]
        header = hdus[0].header
        assert (header["NBADPIX"], header["NHOT"], header["NLOW"]) == (3, 2, 2)
        assert header["TICKET"] == "DY-1337"
        assert header["DATE"] == "2026-12-17"
        assert header["BPM HOT RULE"] == "rule text"
        assert "night 2026-05-14" in str(header["HISTORY"])


frame_row = tuple[str, str, str, float, str, np.ndarray, bool | str | None]


def _archive(tmpPath: Path, rowsByNight: dict[str, list[frame_row]]) -> Path:
    """A small raw archive: a database with one row per frame, and the frames themselves."""
    connection = sqlite3.connect(tmpPath / "soxspipe.db")
    connection.execute(
        'create table raw_frames (filepath text, "eso seq arm" text, "eso dpr type" text, "eso dpr tech" text, '
        '"night start date" text, exptime real, slit text, binning text, "mjd-obs" real, ignore integer)'
    )
    frames = [(night, row) for night, rows in rowsByNight.items() for row in rows]
    for index, (night, (arm, dprType, tech, exptime, slit, data, simulated)) in enumerate(frames):
        name = f"frame{index}.fits"
        fits.PrimaryHDU(data.astype(np.float32), header=_header(exptime, simulated)).writeto(tmpPath / name)
        connection.execute(
            "insert into raw_frames values (?,?,?,?,?,?,?,?,?,0)",
            (f"./{name}", arm, dprType, tech, night, exptime, slit, "1x1", 60000.0 + index),
        )
    connection.commit()
    connection.close()
    return tmpPath


def _dark(level: float | np.ndarray, exptime: float = 600.0, simulated: bool | str | None = None) -> frame_row:
    return ("NIR", "DARK", "IMAGE", exptime, "", np.full((44, 44), level), simulated)


def _small_detector(slitAxis: int) -> object:
    window = {"rows": {"start": 2, "end": 42}, "columns": {"start": 2, "end": 42}}
    return build_tool.detector(window=window, gain=2.0, slitAxis=slitAxis, saturationAdu=3e4)


def test_a_dark_stack_is_trimmed_and_leaves_out_the_excluded_darks(tmp_path: Path) -> None:
    # ARRANGE: THREE GOOD DARKS AND ONE WITH THE SIMULATED SLIT WHEEL
    good = np.zeros((44, 44))
    good[12, 22] = 300.0
    rows = [("NIR", "DARK", "IMAGE", 600.0, "", good, None)] * 3
    rows.append(("NIR", "DARK", "IMAGE", 600.0, "", np.full((44, 44), 9999.0), "T"))
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: rows}))

    # ACT
    stack, paths = archive.stack(_small_detector(0), archive.darks("NIR", "2026-01-01", 600.0))

    # ASSERT
    assert len(paths) == 3
    assert stack.shape == (40, 40)
    assert np.argwhere(stack > 0).tolist() == [[10, 20]]
    assert archive.excluded_darks == ["./frame3.fits"]


def test_too_few_frames_for_a_stack_are_refused(tmp_path: Path) -> None:
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: [_dark(0.0)]}))

    with pytest.raises(ValueError, match="1 frame"):
        archive.stack(_small_detector(0), archive.darks("NIR", "2026-01-01", 600.0))


def test_a_night_qualifies_only_on_the_darks_that_survive_the_exclusion(tmp_path: Path) -> None:
    # ARRANGE: 900 s HAS 5 DARKS BUT ONE IS EXCLUDED, SO THE 5 CLEAN 600 s DARKS ARE THE LONGEST USABLE SET
    rows = [_dark(0.0, 900.0)] * 4 + [_dark(0.0, 900.0, "T")] + [_dark(0.0, 600.0)] * 5
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: rows}))

    assert archive.longest_dark_exptime("NIR", NIGHT) == 600.0
    assert archive.excluded_darks == ["./frame4.fits"]


def test_only_nir_darks_are_judged_for_exclusion(tmp_path: Path) -> None:
    """A lamp flat or a VIS dark that carries the card is kept."""
    level = np.zeros((44, 44))
    rows = [("NIR", "LAMP,FLAT", "ECHELLE,SLIT", 90.0, "SLIT1.0", level, "T")] * 3
    rows += [("VIS", "DARK", "IMAGE", 600.0, "", level, "T")] * 3
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: rows}))
    [flats] = archive.flat_groups("NIR", NIGHT).values()

    assert len(archive.stack(_small_detector(0), flats)[1]) == 3
    assert len(archive.stack(_small_detector(1), archive.darks("VIS", NIGHT, 600.0))[1]) == 3
    assert archive.excluded_darks == []


def test_a_frame_read_for_two_stacks_is_counted_once(tmp_path: Path) -> None:
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: [_dark(0.0)] * 3}))
    paths = archive.darks("NIR", NIGHT, 600.0)

    archive.stack(_small_detector(0), paths)
    archive.stack(_small_detector(0), paths)

    assert archive.framesUsed == paths


def test_a_stack_with_a_non_finite_pixel_is_refused_with_its_count(tmp_path: Path) -> None:
    """A NaN fails every threshold, so it would pass as a good pixel."""
    broken = np.zeros((44, 44))
    broken[12, 22] = np.nan
    broken[13, 22] = np.inf
    broken[0, 0] = np.nan  # OUTSIDE THE SCIENCE WINDOW, SO NOT COUNTED
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: [_dark(broken)] * 3}))

    with pytest.raises(ValueError, match="2 non-finite pixel"):
        archive.stack(_small_detector(0), archive.darks("NIR", NIGHT, 600.0))


def test_a_workspace_path_with_uri_characters_is_opened(tmp_path: Path) -> None:
    folder = tmp_path / "raw ?mode=rw #1 100%41"
    folder.mkdir()
    archive = build_tool.raw_archive(_archive(folder, {NIGHT: [_dark(0.0)] * 3}))

    assert len(archive.darks("NIR", NIGHT, 600.0)) == 3


def test_the_nir_map_is_built_from_a_workspace_on_disk(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """From the archive query through the stacks to the written map, with one excluded dark on the first night."""
    # ARRANGE: A HOT PIXEL AT (10, 20) AND A LOW PIXEL AT (20, 20) OF THE TRIMMED FRAME, ON FOUR NIGHTS
    nights = {"P1": ("2026-01-01", "2026-01-02"), "P2": ("2026-02-01", "2026-02-02")}
    for name in ("NIR_DARK_NIGHTS", "NIR_FLAT_NIGHTS"):
        monkeypatch.setattr(build_tool, name, nights)
    monkeypatch.setattr(build_tool, "NIR_REFERENCE_NIGHT", "2026-01-01")
    longDark = np.zeros((44, 44))
    longDark[12, 22] = 600.0
    flat = np.full((44, 44), 5000.0)
    flat[22, 22] = 2500.0
    rows = [_dark(longDark)] * 5 + [_dark(0.0, 5.0)] * 3
    rows += [("NIR", "LAMP,FLAT", "ECHELLE,SLIT", 5.0, "SLIT1.0", flat, None)] * 3
    rowsByNight = {night: rows for pair in nights.values() for night in pair}
    rowsByNight["2026-01-01"] = [_dark(9999.0, simulated="T"), *rows]
    archive = build_tool.raw_archive(_archive(tmp_path, rowsByNight))

    # ACT
    build_tool.build_nir_map(archive, _small_detector(0), tmp_path, {"1x1": "map.fits"}, "2026-12-17")

    # ASSERT
    with fits.open(tmp_path / "map.fits") as hdus:
        assert np.argwhere(hdus[0].data > 0).tolist() == [[10, 20], [20, 20]]
        assert hdus["REASON"].data[[10, 20], [20, 20]].tolist() == [1, 4]
        header = hdus[0].header
        assert header["BPM DARK CHECKED"] == 21
        assert header["BPM DARK EXCLUDED"] == 1
        assert "5 x 600 s of 2026-01-01" in str(header["HISTORY"])


def test_the_flat_response_of_a_night_uses_the_dark_nearest_in_exposure_time(tmp_path: Path) -> None:
    # ARRANGE: THE 5 s DARK CARRIES A PEDESTAL THE 3.75 s FLAT SHARES; THE 15 s DARK WOULD GIVE THE WRONG RESPONSE
    flat = np.full((44, 44), 5100.0)
    flat[22, 22] = 100.0 + 2500.0
    rows = [("NIR", "DARK", "IMAGE", 5.0, "", np.full((44, 44), 100.0), None)] * 3
    rows += [("NIR", "DARK", "IMAGE", 15.0, "", np.full((44, 44), 2000.0), None)] * 3
    rows += [("NIR", "LAMP,FLAT", "ECHELLE,SLIT", 3.75, "SLIT1.0", flat, None)] * 3
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: rows}))

    # ACT
    response, _ = build_tool.night_response(archive, "NIR", _small_detector(0), "2026-01-01")

    # ASSERT
    assert response[20, 20] == pytest.approx(0.5)


def test_the_flat_response_of_a_vis_night_removes_the_bias(tmp_path: Path) -> None:
    flat = np.full((44, 44), 5100.0)
    flat[22, 22] = 100.0 + 2500.0
    rows = [("VIS", "BIAS", "IMAGE", 0.0, "", np.full((44, 44), 100.0), None)] * 3
    rows += [("VIS", "LAMP,FLAT", "ECHELLE,SLIT", 10.0, "SLIT1.0", flat, None)] * 3
    archive = build_tool.raw_archive(_archive(tmp_path, {NIGHT: rows}))

    response, _ = build_tool.night_response(archive, "VIS", _small_detector(1), "2026-01-01")

    assert response[20, 20] == pytest.approx(0.5)


def test_a_night_with_no_flat_group_is_refused(tmp_path: Path) -> None:
    archive = build_tool.raw_archive(
        _archive(tmp_path, {NIGHT: [("VIS", "BIAS", "IMAGE", 0.0, "", np.zeros((44, 44)), None)] * 3})
    )

    with pytest.raises(ValueError, match="no lamp-flat group"):
        build_tool.night_response(archive, "VIS", _small_detector(1), "2026-01-01")


def test_main_builds_every_soxs_map_and_reports_the_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The whole build on a fake archive, with the stacking replaced by synthetic nights."""
    darks = np.zeros((2040, 2040), dtype=np.float32)
    darks[100, 200] = 600.0
    nirResponse = np.ones((2040, 2040))
    nirResponse[300, 400] = 0.5
    visResponse = np.ones((4096, 808))
    visResponse[2354, 304:306] = 0.7
    visDark = np.zeros((4096, 808), dtype=np.float32)
    visDark[2055, 169] = 50.0

    class fake_archive:
        excluded_darks: list[str] = []
        checked_darks: list[str] = []

        def __init__(self, root: object) -> None:
            self.framesUsed = ["./one.fits"]

        def darks(self, arm: str, night: str, exptime: float) -> list[str]:
            return [arm]

        def biases(self, night: str) -> list[str]:
            return ["BIAS"]

        def longest_dark_exptime(self, arm: str, night: str) -> float:
            return 600.0

        def stack(self, camera: object, paths: list[str]) -> tuple[np.ndarray, list[str]]:
            return {"NIR": darks, "VIS": visDark, "BIAS": np.zeros((4096, 808), np.float32)}[paths[0]], paths

    def fake_response(archive: object, arm: str, camera: object, night: str) -> tuple[np.ndarray, np.ndarray]:
        response = nirResponse if arm == "NIR" else visResponse
        return response, np.full(response.shape, 0.01)

    monkeypatch.setattr(build_tool, "raw_archive", fake_archive)
    monkeypatch.setattr(build_tool, "night_response", fake_response)

    status = build_tool.main(["--archive", str(tmp_path), "--out-dir", str(tmp_path), "--date", "2026-12-17"])

    assert status == 0
    counts = {path.name: int(fits.getdata(path).sum()) for path in tmp_path.glob("*.fits")}
    assert counts == {
        "BP_MAP_RP_NIR.fits": 2,
        "BP_MAP_RP_VIS_1x1.fits": 3,
        "BP_MAP_RP_VIS_2x1.fits": 2,
        "BP_MAP_RP_VIS_2x2.fits": 2,
    }
    assert "stability gate" in capsys.readouterr().out
