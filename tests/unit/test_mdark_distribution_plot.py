"""The master dark writes a pixel-distribution QC plot beside the master dark, as the master bias does (DY-1330)."""

from __future__ import annotations

from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.recipes.soxs_mdark import soxs_mdark
from tests.factories import instrument_header, product_table, qc_table

pytestmark = pytest.mark.unit

# THE MODULE, NOT THE CLASS THE PACKAGE RE-EXPORTS UNDER THE SAME NAME
mdarkModule = import_module("soxspipe.recipes.soxs_mdark")
distributionModule = import_module("soxspipe.commonutils.distribution_qc")

SHAPE = (40, 40)
DARK_LEVEL = 20.0
FRAME_RON = 3.0
HOT_PIXEL_FLUX = 4000.0
HOT_PIXEL_POSITIONS = [(5, 7), (20, 30), (33, 2)]
FRAME_COUNT = 3


def _dark_frame(seed: int, *, hotPixels: bool = True, instrument: str = "soxs", arm: str = "VIS") -> CCDData:
    """Return a raw dark frame with Gaussian noise and, optionally, a few hot pixels."""
    rng = np.random.default_rng(seed)
    data = rng.normal(loc=DARK_LEVEL, scale=FRAME_RON, size=SHAPE).astype(np.float32)
    if hotPixels:
        for position in HOT_PIXEL_POSITIONS:
            data[position] = HOT_PIXEL_FLUX
    return CCDData(
        data,
        unit=u.electron,
        meta=instrument_header(instrument=instrument, arm=arm),
        mask=np.zeros(SHAPE, dtype=bool),
        uncertainty=StdDevUncertainty(np.full(SHAPE, FRAME_RON), unit=u.electron),
    )


class _Frames:
    """Expose the image-collection surface the dark stack reads."""

    def __init__(self, frames: list[CCDData]) -> None:
        self.files = [f"dark_{index}.fits" for index in range(len(frames))]
        self._frames = frames

    def ccds(self, *, ccd_kwargs: dict[str, str]) -> list[CCDData]:
        assert ccd_kwargs["hdu_mask"] == "QUAL"
        return self._frames


def _recipe(
    log: object,
    tmp_path: Path,
    frames: list[CCDData] | None = None,
    *,
    instrument: str = "soxs",
    arm: str = "VIS",
) -> soxs_mdark:
    """Return the minimal mutable state the dark stack and the QC plot read."""
    recipe = soxs_mdark.__new__(soxs_mdark)
    recipe.log = log
    recipe.arm = arm
    recipe.settings = {"instrument": instrument}
    recipe.kw = keyword_lookup(log=log, settings=recipe.settings).get
    recipe.imageType = "DARK"
    recipe.debug = False
    recipe.verbose = False
    recipe.recipeName = "soxs-mdark"
    recipe.dateObs = "2024-01-02T03:04:05"
    recipe.qcDir = str(tmp_path)
    recipe.qc = qc_table().iloc[0:0].copy()
    recipe.products = product_table().iloc[0:0].copy()
    recipe.recipeSettings = {
        "frame-clipping-sigma": 3,
        "frame-clipping-iterations": 3,
        "stacked-clipping-sigma": 5,
        "stacked-clipping-iterations": 3,
    }
    if frames is not None:
        recipe.inputFrames = _Frames(frames)
    return recipe


def _stack_of(frames: list[CCDData]) -> CCDData:
    """Return a stand-in stacked noise frame: the mean of the frames' noise with no flagged pixels."""
    mean = np.mean([frame.data for frame in frames], axis=0)
    return CCDData(
        mean - mean.mean(),
        unit=u.electron,
        mask=np.zeros(SHAPE, dtype=bool),
        uncertainty=StdDevUncertainty(np.ones(SHAPE), unit=u.electron),
    )


def _combined(recipe: soxs_mdark, monkeypatch: pytest.MonkeyPatch) -> tuple:
    """Run the real dark combination with a stand-in stack and return what it returns."""

    def fake_stack(**kwargs: object) -> CCDData:
        return _stack_of(kwargs["frames"])

    monkeypatch.setattr(recipe, "clip_and_stack", fake_stack)
    return recipe._combine_dark_frames()


def _summary(**overrides: object) -> dict[str, object]:
    """Return a dark-distribution summary for a frame with no hot pixels."""
    rng = np.random.default_rng(3)
    arguments = {
        "rawPixels": rng.normal(loc=DARK_LEVEL, scale=FRAME_RON, size=5000),
        "frameRon": FRAME_RON,
        "frameLevel": DARK_LEVEL,
        "masterPixels": rng.normal(loc=DARK_LEVEL, scale=1.0, size=5000),
        "rawRon": 2.5,
        "masterRon": 1.0,
        "masterMedianFlux": 19.5,
    }
    arguments.update(overrides)
    return mdarkModule.dark_distribution_summary(**arguments)


def _row(summary: dict[str, object], label: str) -> list[str]:
    rows = [row for row in summary["statsTable"]["rows"] if row[0] == label]
    assert len(rows) == 1
    return rows[0]


def test_summary_edges_span_five_frame_rons_around_the_frame_level_when_no_pixel_is_outside() -> None:
    """With no hot pixels the dark histogram range is the bias range: the level plus or minus five frame RONs."""
    # ARRANGE / ACT
    summary = _summary(rawPixels=np.array([18.0, 20.0, 22.0]), masterPixels=np.array([19.0, 21.0]))

    # ASSERT
    binEdges = summary["binEdges"]
    assert binEdges[0] == pytest.approx(DARK_LEVEL - 5 * FRAME_RON)
    assert binEdges[-1] == pytest.approx(DARK_LEVEL + 5 * FRAME_RON)
    assert len(binEdges) == distributionModule.HISTOGRAM_BINS + 1


def test_summary_edges_reach_the_hot_pixel_tail() -> None:
    """A hot pixel far above the core stays on the axes: the range is widened to hold it."""
    # ARRANGE
    rng = np.random.default_rng(4)
    rawPixels = np.concatenate([rng.normal(DARK_LEVEL, FRAME_RON, 5000), [HOT_PIXEL_FLUX]])

    # ACT
    summary = _summary(rawPixels=rawPixels)

    # ASSERT
    binEdges = summary["binEdges"]
    assert binEdges[0] <= rawPixels.min()
    assert binEdges[-1] >= HOT_PIXEL_FLUX
    assert np.all(np.diff(binEdges) > 0)


def test_summary_keeps_the_core_resolved_when_the_tail_is_extreme() -> None:
    """A very hot pixel adds bins, up to a limit, so the core is still more than a handful of bins wide."""
    # ARRANGE
    rawPixels = np.array([DARK_LEVEL - 1.0, DARK_LEVEL, DARK_LEVEL + 1.0, 1e7])

    # ACT
    summary = _summary(rawPixels=rawPixels)

    # ASSERT
    binEdges = summary["binEdges"]
    assert len(binEdges) - 1 <= distributionModule.HISTOGRAM_MAX_BINS
    assert binEdges[-1] >= 1e7


def test_summary_reaches_a_hot_pixel_in_the_master_dark() -> None:
    """A hot pixel that survives the stack is on the axes too."""
    # ARRANGE
    masterPixels = np.array([DARK_LEVEL, DARK_LEVEL + 1.0, 900.0])

    # ACT
    summary = _summary(masterPixels=masterPixels)

    # ASSERT
    assert summary["binEdges"][-1] >= 900.0


def test_summary_falls_back_to_the_data_range_when_the_frame_ron_is_zero() -> None:
    """A zero frame RON gives finite, increasing edges that still cover the hot pixel."""
    # ARRANGE
    rawPixels = np.array([19.0, 20.0, 21.0, HOT_PIXEL_FLUX])

    # ACT
    summary = _summary(rawPixels=rawPixels, frameRon=0.0)

    # ASSERT
    binEdges = summary["binEdges"]
    assert np.all(np.isfinite(binEdges))
    assert np.all(np.diff(binEdges) > 0)
    assert binEdges[0] <= 19.0
    assert binEdges[-1] >= HOT_PIXEL_FLUX


def test_summary_table_lists_the_raw_frame_the_master_and_the_recorded_qcs() -> None:
    """The table holds the raw frame and master dark, with dashes for the QCs that are not pixel statistics."""
    # ARRANGE
    rawPixels = np.array([10.0, 20.0, 60.0])
    masterPixels = np.array([19.0, 21.0])

    # ACT
    summary = _summary(rawPixels=rawPixels, masterPixels=masterPixels)

    # ASSERT
    statsTable = summary["statsTable"]
    assert statsTable["columns"] == ["", "mean (e-)", "median (e-)", "RON (e-)"]
    assert _row(summary, "raw frame") == ["raw frame", "30.00", "20.00", "3.00"]
    assert _row(summary, "master dark") == ["master dark", "20.00", "20.00", "1.00"]
    assert _row(summary, "RAW RON (QC)") == ["RAW RON (QC)", "—", "—", "2.50"]
    assert _row(summary, "MDARK MEDIAN (QC)") == ["MDARK MEDIAN (QC)", "—", "19.50", "—"]


def test_summary_table_dashes_a_raw_ron_that_was_not_measured() -> None:
    """With fewer than two raw frames there is no RAW RON QC, and its cell holds a dash."""
    # ARRANGE / ACT
    summary = _summary(rawRon=None)

    # ASSERT
    assert _row(summary, "RAW RON (QC)")[3] == "—"


@pytest.mark.parametrize("emptySample", ["rawPixels", "masterPixels"])
def test_summary_rejects_a_sample_with_no_pixels(emptySample: str) -> None:
    """A sample with no usable pixels fails with a clear message instead of plotting NaN."""
    # ARRANGE
    overrides = {emptySample: np.array([])}

    # ACT / ASSERT
    with pytest.raises(ValueError, match="no finite, unmasked pixels to plot in the dark distribution QC plot"):
        _summary(**overrides)


def test_the_raw_frame_sample_keeps_hot_pixels_and_drops_bad_pixels(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The plotted raw frame keeps the pixels the frame clip masks, so the hot-pixel tail shows."""
    # ARRANGE
    frames = [_dark_frame(seed) for seed in range(FRAME_COUNT)]
    frames[0].mask[0, 0] = True
    frames[0].data[1, 1] = np.nan
    firstFrameData = frames[0].data.copy()
    recipe = _recipe(log, tmp_path, frames)

    # ACT
    sample = _combined(recipe, monkeypatch)[4]

    # ASSERT
    assert sample["pixels"].max() == pytest.approx(HOT_PIXEL_FLUX)
    assert len(sample["pixels"]) == firstFrameData.size - 2
    assert sample["frameRon"] == pytest.approx(FRAME_RON, rel=0.2)
    assert sample["frameLevel"] == pytest.approx(DARK_LEVEL, abs=1.0)


def test_the_raw_frame_sample_carries_the_frame_clip_limits(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The limits the recipe clips each raw frame at sit between the dark level and the hot pixels."""
    # ARRANGE
    frames = [_dark_frame(seed) for seed in range(FRAME_COUNT)]
    recipe = _recipe(log, tmp_path, frames)

    # ACT
    sample = _combined(recipe, monkeypatch)[4]

    # ASSERT
    lower, upper = sample["clipLimits"]
    assert lower < DARK_LEVEL < upper
    assert upper < HOT_PIXEL_FLUX
    assert upper == pytest.approx(DARK_LEVEL + 3 * FRAME_RON, abs=FRAME_RON)


def test_the_raw_frame_sample_is_the_earliest_frame(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The plotted frame is the first of the collection, which the recipe sorts by MJD-OBS."""
    # ARRANGE
    frames = [_dark_frame(seed, hotPixels=False) for seed in range(2)]
    frames[0].data[2, 2] = 500.0
    recipe = _recipe(log, tmp_path, frames)

    # ACT
    sample = _combined(recipe, monkeypatch)[4]

    # ASSERT
    assert sample["pixels"].max() == pytest.approx(500.0)


def _plot_inputs() -> tuple[dict[str, object], CCDData]:
    """Return a raw-frame sample with hot pixels and a master dark with a masked pixel."""
    rng = np.random.default_rng(5)
    rawPixels = np.concatenate([rng.normal(DARK_LEVEL, FRAME_RON, 4000), [HOT_PIXEL_FLUX] * 3])
    rawFrameSample = {
        "pixels": rawPixels,
        "frameRon": FRAME_RON,
        "frameLevel": DARK_LEVEL,
        "clipLimits": (DARK_LEVEL - 9.0, DARK_LEVEL + 9.0),
    }
    masterFrame = CCDData(rng.normal(DARK_LEVEL, 1.0, size=(20, 20)), unit=u.electron)
    masterFrame.mask = np.zeros((20, 20), dtype=bool)
    masterFrame.mask[0, 0] = True
    return rawFrameSample, masterFrame


def _plot(recipe: soxs_mdark, rawFrameSample: dict[str, object], masterFrame: CCDData) -> str:
    return recipe.plot_dark_distribution_qc(
        rawFrameSample=rawFrameSample,
        masterFrame=masterFrame,
        rawRon=2.5,
        masterRon=1.0,
        masterMedianFluxLevel=19.5,
        productPath="/products/MASTER_DARK_VIS.fits",
    )


def test_plot_writes_a_pdf_named_after_the_master_dark_in_the_qc_directory(log: object, tmp_path: Path) -> None:
    """The plot is `<product stem>_DARK_DISTRIBUTION_QC_PLOT.pdf` in the QC directory."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawFrameSample, masterFrame = _plot_inputs()

    # ACT
    filePath = _plot(recipe, rawFrameSample, masterFrame)

    # ASSERT
    assert filePath == str(tmp_path / "MASTER_DARK_VIS_DARK_DISTRIBUTION_QC_PLOT.pdf")
    assert Path(filePath).read_bytes().startswith(b"%PDF")


@pytest.mark.parametrize("arm", ["UVB", "VIS", "NIR"])
def test_plot_registers_a_qc_pdf_product_for_every_arm(log: object, tmp_path: Path, arm: str) -> None:
    """The plot is one products-table row, file type PDF and label QC, as the bias plot is, whatever the arm."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    recipe.arm = arm
    rawFrameSample, masterFrame = _plot_inputs()

    # ACT
    filePath = _plot(recipe, rawFrameSample, masterFrame)

    # ASSERT
    assert len(recipe.products) == 1
    row = recipe.products.iloc[0]
    assert row["soxspipe_recipe"] == "soxs-mdark"
    assert row["product_label"] == "DARK_DISTRIBUTION_QC_PLOT"
    assert row["file_name"] == "MASTER_DARK_VIS_DARK_DISTRIBUTION_QC_PLOT.pdf"
    assert row["file_path"] == filePath
    assert row["file_type"] == "PDF"
    assert row["label"] == "QC"
    assert row["product_desc"] == f"{arm} raw vs master dark pixel-flux distribution"


def test_plot_histogram_range_includes_the_hot_pixels(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The edges the plot is drawn with reach the hot pixels of the raw frame."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawFrameSample, masterFrame = _plot_inputs()
    summaries = []
    realSummary = mdarkModule.dark_distribution_summary

    def recording_summary(**kwargs: object) -> dict[str, object]:
        summary = realSummary(**kwargs)
        summaries.append(summary)
        return summary

    monkeypatch.setattr(mdarkModule, "dark_distribution_summary", recording_summary)

    # ACT
    _plot(recipe, rawFrameSample, masterFrame)

    # ASSERT
    assert summaries[0]["binEdges"][-1] >= HOT_PIXEL_FLUX


def test_plot_raises_a_clear_error_when_the_master_dark_has_no_usable_pixels(log: object, tmp_path: Path) -> None:
    """A master dark with every pixel masked stops the recipe, with no plot written and no product recorded."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawFrameSample, masterFrame = _plot_inputs()
    masterFrame.mask = np.ones((20, 20), dtype=bool)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="The master dark has no finite, unmasked pixels"):
        _plot(recipe, rawFrameSample, masterFrame)
    assert recipe.products.empty
    assert list(tmp_path.glob("*.pdf")) == []


def test_plot_raises_a_clear_error_when_the_raw_frame_has_no_usable_pixels(log: object, tmp_path: Path) -> None:
    """A raw frame with no finite, unflagged pixels stops the recipe rather than plotting NaN."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawFrameSample, masterFrame = _plot_inputs()
    rawFrameSample["pixels"] = np.array([])

    # ACT / ASSERT
    with pytest.raises(ValueError, match="The raw frame has no finite, unmasked pixels"):
        _plot(recipe, rawFrameSample, masterFrame)
    assert recipe.products.empty


def test_plot_leaves_no_open_figures(log: object, tmp_path: Path) -> None:
    """The figure is closed once the PDF is saved."""
    # ARRANGE
    recipe = _recipe(log, tmp_path)
    rawFrameSample, masterFrame = _plot_inputs()
    openFigures = plt.get_fignums()

    # ACT
    _plot(recipe, rawFrameSample, masterFrame)

    # ASSERT
    assert plt.get_fignums() == openFigures


def _drawn_axes() -> tuple[plt.Figure, plt.Axes]:
    rawFrameSample, masterFrame = _plot_inputs()
    masterPixels = masterFrame.data[~masterFrame.mask]
    summary = _summary(rawPixels=rawFrameSample["pixels"], masterPixels=masterPixels)
    fig, ax = plt.subplots()
    mdarkModule._draw_dark_distribution(
        ax, rawFrameSample["pixels"], masterPixels, summary, "VIS", rawFrameSample["clipLimits"], clipSigma=3
    )
    return fig, ax


def test_draw_marks_the_frame_clip_limits() -> None:
    """Two vertical lines mark the limits the recipe clips each raw frame at, with one legend entry."""
    # ARRANGE / ACT
    fig, ax = _drawn_axes()

    # ASSERT
    try:
        limitLines = [line for line in ax.get_lines() if line.get_linestyle() == "--"]
        assert len(limitLines) == 2
        assert sorted(line.get_xdata()[0] for line in limitLines) == [DARK_LEVEL - 9.0, DARK_LEVEL + 9.0]
        legendTexts = [text.get_text() for text in ax.get_legend().get_texts()]
        assert sum(text.startswith("frame clip") for text in legendTexts) == 1
    finally:
        plt.close(fig)


def test_draw_adds_the_stats_table_below_the_axes() -> None:
    """The statistics are one axes table with the four rows of the summary and no free text."""
    # ARRANGE / ACT
    fig, ax = _drawn_axes()

    # ASSERT
    try:
        assert len(ax.tables) == 1
        assert len(ax.texts) == 0
        assert len(ax.tables[0].get_celld()) == 5 * 4
        assert "dark" in ax.get_title()
    finally:
        plt.close(fig)


@pytest.mark.parametrize(
    ("instrument", "arm"),
    [("soxs", "VIS"), ("soxs", "NIR"), ("xsh", "UVB")],
    ids=["soxs-vis", "soxs-nir", "xshooter-uvb"],
)
def test_a_synthetic_dark_set_with_hot_pixels_is_combined_plotted_and_registered(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, instrument: str, arm: str
) -> None:
    """The real combination of a dark set feeds the plot, which is written, registered and reaches the hot pixels."""
    # ARRANGE
    frames = [_dark_frame(seed, instrument=instrument, arm=arm) for seed in range(FRAME_COUNT)]
    recipe = _recipe(log, tmp_path, frames, instrument=instrument, arm=arm)
    summaries = []
    realSummary = mdarkModule.dark_distribution_summary

    def recording_summary(**kwargs: object) -> dict[str, object]:
        summary = realSummary(**kwargs)
        summaries.append(summary)
        return summary

    monkeypatch.setattr(mdarkModule, "dark_distribution_summary", recording_summary)

    # ACT
    master, medianFlux, _meanFrameRon, masterRon, rawFrameSample = recipe._combine_dark_frames()
    filePath = recipe.plot_dark_distribution_qc(
        rawFrameSample=rawFrameSample,
        masterFrame=master,
        rawRon=None,
        masterRon=masterRon,
        masterMedianFluxLevel=medianFlux,
        productPath="/products/MASTER_DARK.fits",
    )

    # ASSERT
    assert Path(filePath).read_bytes().startswith(b"%PDF")
    row = recipe.products.iloc[0]
    assert (row["file_type"], row["label"], row["file_path"]) == ("PDF", "QC", filePath)
    assert row["product_desc"] == f"{arm} raw vs master dark pixel-flux distribution"
    binEdges = summaries[0]["binEdges"]
    assert binEdges[0] <= rawFrameSample["pixels"].min()
    assert binEdges[-1] >= HOT_PIXEL_FLUX
