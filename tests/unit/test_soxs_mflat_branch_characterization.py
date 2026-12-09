"""Characterization of `soxs_mflat.produce_product` and `calibrate_frame_set` branches.

These tests pin what `produce_product` and `calibrate_frame_set` do today.

Two of the three defects they were written for are now fixed and pinned as
intended: the instrument branch that only ever bound `domeflatCollection` for
SOXS (DY-120), and the stale order-table path that leaked from one lamp into
the next (DY-121). Anything still pinned as found, rather than as intended,
says so in its own docstring.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.recipes.soxs_mflat import soxs_mflat
from tests.factories import prepared_fits, synthetic_ccd
from tests.unit.test_soxs_mflat_characterization import (
    _new_bare_recipe,
    _stub_shared_collaborators,
    soxs_mflat_module,
)

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------------
# shared helpers -- produce_product
# ---------------------------------------------------------------------------


def _median_flux_df() -> pd.DataFrame:
    """Return a fresh, single-order median-flux table.

    A fresh instance is required on every call: the production code renames
    columns on this frame `inplace=True`, so a shared instance reused across
    lamps would carry a stale column name into the next lamp's iteration.
    """
    return pd.DataFrame({"order": [10], "medianFlux": [100.0]})


class _EmptyOrderTableCollection:
    """Order-table lookup double that never finds a match."""

    def filter(self, **_: object) -> _EmptyOrderTableCollection:
        return self

    def files_filtered(self, *, include_path: bool) -> list[str]:
        assert include_path is True
        return []


class _RecordingOrderTableCollection:
    """Order-table lookup double recording every filter dict it receives."""

    def __init__(self, orderTablePath: str, calls: list[dict[str, str]]) -> None:
        self._orderTablePath = orderTablePath
        self._calls = calls

    def filter(self, **filters: object) -> _RecordingOrderTableCollection:
        self._calls.append(dict(filters))
        return self

    def files_filtered(self, *, include_path: bool) -> list[str]:
        assert include_path is True
        return [self._orderTablePath]


class _FilesFilteredResult:
    """A single filtered order-table lookup result."""

    def __init__(self, files: list[str]) -> None:
        self._files = files

    def files_filtered(self, *, include_path: bool) -> list[str]:
        assert include_path is True
        return list(self._files)


class _TaggedOrderTableCollection:
    """Order-table lookup double keyed by the exact filter dict a lamp passes."""

    def __init__(self, filesByFilter: dict[tuple[tuple[str, str], ...], list[str]]) -> None:
        self._filesByFilter = filesByFilter

    def filter(self, **filters: object) -> _FilesFilteredResult:
        key = tuple(sorted(filters.items()))
        return _FilesFilteredResult(self._filesByFilter.get(key, []))


def _make_tagged_fake_edges(recipe: soxs_mflat, pathsByTag: dict[str, Path]) -> type:
    """Return a `detect_order_edges` double whose product path depends on the lamp tag."""

    class FakeEdges:
        def __init__(self, **kwargs: object) -> None:
            self._products = kwargs["productsTable"]
            self._qc = kwargs["qcTable"]
            self._tag = kwargs["tag"]

        def get(self) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
            path = pathsByTag[self._tag]
            row = {
                "soxspipe_recipe": recipe.recipeName,
                "product_label": f"ORDER_LOC{self._tag}",
                "product_desc": "table of coefficients from polynomial fits to order locations",
                "file_name": Path(path).name,
                "file_type": "FITS",
                "obs_date_utc": "2024-01-02T03:04:05.678",
                "reduction_date_utc": "2024-01-02T04:05:06",
                "file_path": str(path),
                "label": "PROD",
            }
            products = pd.concat([self._products, pd.DataFrame([row])], ignore_index=True)
            return products, self._qc.copy(deep=True), pd.DataFrame({"order": [10], "count": [5]})

    return FakeEdges


def test_x_shooter_order_table_filter_carries_object_key_only_for_a_tagged_lamp(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The untagged lamp filters on `PRO_CATG` alone; a tagged X-Shooter lamp adds `OBJECT`."""
    # ARRANGE
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_VIS.fits", seed=901)
    flatFrame = synthetic_ccd(seed=902, prepared=True)
    dFrame = synthetic_ccd(seed=903, prepared=True)
    stitched = synthetic_ccd(seed=904, prepared=True)

    recipe = _new_bare_recipe(
        log,
        tmp_path,
        orderPath,
        subtractBackground=False,
        calibratedFlatFiles=["flat.fits"],
        dFlatFiles=["dflat.fits"],
        qFlatFiles=[],
        domeFlatFiles=[],
    )
    recipe.inst = "xsh"
    filterCalls: list[dict[str, str]] = []
    recipe.inputFrames = _RecordingOrderTableCollection(str(orderPath), filterCalls)

    monkeypatch.setattr(recipe, "calibrate_frame_set", lambda: ([flatFrame], [dFrame], [], []))
    monkeypatch.setattr(recipe, "normalise_flats", lambda cf, orderTablePath, **k: [cf[0].copy()])
    monkeypatch.setattr(recipe, "clip_and_stack", lambda **k: k["frames"][0].copy())
    monkeypatch.setattr(recipe, "mask_low_sens_pixels", lambda **k: (k["frame"].copy(), _median_flux_df()))
    monkeypatch.setattr(recipe, "_write", lambda *a, **k: str(tmp_path / "MFLAT.fits"))
    monkeypatch.setattr(recipe, "stitch_uv_mflats", lambda *a, **k: stitched)
    _stub_shared_collaborators(recipe, monkeypatch, orderPath)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert filterCalls[0] == {"PRO_CATG": "ORDER_TAB_VIS"}
    assert filterCalls[1] == {"PRO_CATG": "ORDER_TAB_VIS", "OBJECT": "LAMP,DORDERDEF"}


def test_a_missing_order_table_for_the_first_lamp_raises_file_not_found(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A lamp with flats but no order table reports the missing input and records no order table."""
    # ARRANGE
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_VIS.fits", seed=910)
    flatFrame = synthetic_ccd(seed=911, prepared=True)

    recipe = _new_bare_recipe(
        log,
        tmp_path,
        orderPath,
        subtractBackground=False,
        calibratedFlatFiles=["flat.fits"],
        dFlatFiles=[],
        qFlatFiles=[],
        domeFlatFiles=[],
    )
    recipe.inputFrames = _EmptyOrderTableCollection()
    monkeypatch.setattr(recipe, "calibrate_frame_set", lambda: ([flatFrame], [], [], []))
    _stub_shared_collaborators(recipe, monkeypatch, orderPath)

    # ACT / ASSERT
    with pytest.raises(FileNotFoundError, match="needs an order-locations table"):
        recipe.produce_product()
    assert recipe.lampProducts == {}


def test_a_missing_dlamp_order_table_raises_instead_of_reusing_the_plain_lamps_table(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A lamp is never normalised against another lamp's order table, and records no products of its own.

    `orderTablePath` is reassigned twice per successful lamp: once from the
    order-table lookup at the top of the loop, and again near the bottom from
    the just-detected `ORDER_LOC<tag>` row in `self.products`. A lamp whose
    own lookup finds nothing must not inherit the previous lamp's path, and
    must not leave an entry in `self.lampProducts` that a later lookup by
    lamp tag could read.
    """
    # ARRANGE
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_VIS.fits", seed=920)
    untaggedSource = tmp_path / "untagged_source.fits"
    qlampSource = tmp_path / "qlamp_source.fits"
    untaggedSource.write_bytes(b"")
    qlampSource.write_bytes(b"")

    plainFrame = synthetic_ccd(seed=921, prepared=True)
    dFrame = synthetic_ccd(seed=922, prepared=True)
    qFrame = synthetic_ccd(seed=923, prepared=True)
    stitched = synthetic_ccd(seed=924, prepared=True)

    recipe = _new_bare_recipe(
        log,
        tmp_path,
        orderPath,
        subtractBackground=False,
        calibratedFlatFiles=["flat.fits"],
        dFlatFiles=["dflat.fits"],
        qFlatFiles=["qflat.fits"],
        domeFlatFiles=[],
    )
    recipe.inst = "xsh"
    recipe.inputFrames = _TaggedOrderTableCollection(
        {
            (("PRO_CATG", "ORDER_TAB_VIS"),): [str(untaggedSource)],
            (("OBJECT", "LAMP,DORDERDEF"), ("PRO_CATG", "ORDER_TAB_VIS")): [],
            (("OBJECT", "LAMP,QORDERDEF"), ("PRO_CATG", "ORDER_TAB_VIS")): [str(qlampSource)],
        }
    )

    pathsByTag = {
        "": tmp_path / "ORDER_LOC.fits",
        "_DLAMP": tmp_path / "ORDER_LOC_DLAMP.fits",
        "_QLAMP": tmp_path / "ORDER_LOC_QLAMP.fits",
    }
    receivedOrderTablePaths: dict[str, str] = {}

    def fake_normalise(cf: list[CCDData], orderTablePath: str, lamp: str = "", **_: object) -> list[CCDData]:
        receivedOrderTablePaths[lamp] = orderTablePath
        return [cf[0].copy()]

    monkeypatch.setattr(recipe, "calibrate_frame_set", lambda: ([plainFrame], [dFrame], [qFrame], []))
    monkeypatch.setattr(recipe, "normalise_flats", fake_normalise)
    monkeypatch.setattr(recipe, "clip_and_stack", lambda **k: k["frames"][0].copy())
    monkeypatch.setattr(recipe, "mask_low_sens_pixels", lambda **k: (k["frame"].copy(), _median_flux_df()))
    monkeypatch.setattr(recipe, "_write", lambda *a, **k: str(tmp_path / "MFLAT.fits"))
    monkeypatch.setattr(recipe, "stitch_uv_mflats", lambda *a, **k: stitched)
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **k: None)
    monkeypatch.setattr(recipe, "report_output", lambda: recipe.qc)
    monkeypatch.setattr(recipe, "clean_up", lambda: None)
    monkeypatch.setattr(soxs_mflat_module, "quicklook_image", lambda **k: None)
    monkeypatch.setattr(
        soxs_mflat_module,
        "unpack_order_table",
        lambda **k: (pd.DataFrame(), pd.DataFrame(), pd.DataFrame()),
    )
    monkeypatch.setattr(soxs_mflat_module, "generic_quality_checks", lambda **k: k["qcTable"])
    monkeypatch.setattr(soxs_mflat_module, "spectroscopic_image_quality_checks", lambda **k: k["qcTable"])
    monkeypatch.setattr(soxs_mflat_module, "detect_order_edges", _make_tagged_fake_edges(recipe, pathsByTag))

    # ACT / ASSERT
    with pytest.raises(FileNotFoundError, match=r"reduce the DLAMP flat frames"):
        recipe.produce_product()

    assert receivedOrderTablePaths[""] == str(untaggedSource)
    # THE D-LAMP IS NEVER NORMALISED AGAINST THE PLAIN LAMP'S ORDER TABLE.
    assert "_DLAMP" not in receivedOrderTablePaths
    assert list(recipe.lampProducts) == [""]
    assert recipe.lampProducts[""].orderTablePath == str(pathsByTag[""])


def test_uv_stitch_is_skipped_when_d_lamp_fluxes_are_missing(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The UV stitch step runs only when both `_DLAMP` and `_QLAMP` flux columns exist."""
    # ARRANGE
    orderPath = prepared_fits(tmp_path / "ORDER_TAB_NIR.fits", seed=930)
    plainFrame = synthetic_ccd(seed=931, prepared=True)
    qFrame = synthetic_ccd(seed=932, prepared=True)
    domeFrame = synthetic_ccd(seed=933, prepared=True)

    recipe = _new_bare_recipe(
        log,
        tmp_path,
        orderPath,
        subtractBackground=False,
        calibratedFlatFiles=["flat.fits"],
        dFlatFiles=[],
        qFlatFiles=["qflat.fits"],
        domeFlatFiles=["domeflat.fits"],
    )
    recipe.arm = "NIR"
    recipe.inputFrames = _RecordingOrderTableCollection(str(orderPath), [])

    monkeypatch.setattr(recipe, "calibrate_frame_set", lambda: ([plainFrame], [], [qFrame], [domeFrame]))
    monkeypatch.setattr(recipe, "normalise_flats", lambda cf, orderTablePath, **k: [cf[0].copy()])
    monkeypatch.setattr(recipe, "clip_and_stack", lambda **k: k["frames"][0].copy())
    monkeypatch.setattr(recipe, "mask_low_sens_pixels", lambda **k: (k["frame"].copy(), _median_flux_df()))
    monkeypatch.setattr(recipe, "_write", lambda *a, **k: str(tmp_path / "MFLAT.fits"))
    stitchCalls = 0

    def fake_stitch(*args: object, **kwargs: object) -> CCDData:
        nonlocal stitchCalls
        stitchCalls += 1
        return plainFrame.copy()

    monkeypatch.setattr(recipe, "stitch_uv_mflats", fake_stitch)
    _stub_shared_collaborators(recipe, monkeypatch, orderPath)

    # ACT
    recipe.produce_product()

    # ASSERT
    assert stitchCalls == 0


# ---------------------------------------------------------------------------
# shared helpers -- calibrate_frame_set
# ---------------------------------------------------------------------------


def _calib_frame(data: np.ndarray, *, dprType: str = "LAMP,D,Q") -> CCDData:
    """Return a mutable CCD frame with deterministic mask and uncertainty."""
    frame = CCDData(data, unit="electron")
    frame.mask = np.zeros(data.shape, dtype=bool)
    frame.uncertainty = StdDevUncertainty(np.ones(data.shape))
    frame.header["WIN_BINX"] = 1
    frame.header["WIN_BINY"] = 1
    frame.header["DPR_TYPE"] = dprType
    return frame


def _calib_recipe(log: Any, *, arm: str = "VIS", inst: str = "soxs") -> soxs_mflat:
    """Return the small recipe state required by `calibrate_frame_set`."""
    recipe = soxs_mflat.__new__(soxs_mflat)
    recipe.log = log
    recipe.kw = lambda key: key
    recipe.arm = arm
    recipe.inst = inst
    recipe.detectorParams = {}
    # THE MASTERS OF THESE DOUBLES ARE NOT ON DISK, SO THEY RECORD NO QUAL REASON BITS (DY-1322)
    recipe._upstream_master_qual = lambda kw, shape: np.zeros(shape, dtype=np.int32)
    return recipe


class _Collection:
    """Small in-memory image collection with the recipe's public surface."""

    def __init__(self, files: list[str], frames: list[CCDData]) -> None:
        self.files = files
        self._frames = frames

    def ccds(self, *, ccd_kwargs: dict[str, str]) -> list[CCDData]:
        assert ccd_kwargs["hdu_uncertainty"] == "ERRS"
        return self._frames

    def headers(self) -> list[dict[str, float]]:
        return [{"MJDOBS": frame.header["MJDOBS"]} for frame in self._frames]


class _Collections:
    """Return collections keyed by the exact filter contract a caller passes, recording every call."""

    def __init__(self, collections: dict[tuple[tuple[str, str], ...], _Collection]) -> None:
        self._collections = collections
        self.calls: list[dict[str, str]] = []

    def filter(self, **filters: str) -> _Collection:
        self.calls.append(dict(filters))
        return self._collections.get(tuple(sorted(filters.items())), _Collection([], []))


def _filters(**filters: str) -> tuple[tuple[str, str], ...]:
    """Make an order-independent collection lookup key."""
    return tuple(sorted(filters.items()))


def test_x_shooter_calibrate_frame_set_calibrates_lamp_flats_and_reports_no_dome_flats(
    log: Any,
) -> None:
    """X-Shooter has no dome flats, so the dome collection is empty and the lamp flats calibrate."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="VIS", inst="xsh")
    bias = _calib_frame(np.full((3, 3), 1.0))
    bias.header["MJDOBS"] = 0.0
    flat = _calib_frame(np.full((3, 3), 5.0))
    flat.header["MJDOBS"] = 1.0
    inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_VIS"): _Collection(["bias_pre.fits"], [bias]),
            _filters(PRO_CATG="MASTER_DARK_VIS"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="IMAGE"): _Collection([], []),
            _filters(DPR_TYPE="DARK", DPR_TECH="IMAGE"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["flat_pre.fits"], [flat]),
            _filters(DPR_TYPE="LAMP,DFLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,QFLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
        }
    )
    recipe.inputFrames = inputFrames
    recipe.detrend = lambda **k: k["inputFrame"].copy()

    # ACT
    calibrated, dcalibrated, qcalibrated, domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert len(calibrated) == 1
    assert dcalibrated == qcalibrated == domecalibrated == []
    assert recipe.calibratedFlatFiles == ["flat.fits"]
    assert recipe.domeFlatFiles == []

    # THE NO-MASTER-DARK, NON-SOXS FALLBACK FILTERS ON `LAMP,FLAT`/`IMAGE`.
    assert _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="IMAGE") in [_filters(**call) for call in inputFrames.calls]

    # THE DOME LOOKUP MUST BE ISSUED ON THE X-SHOOTER PATH TOO. AN EMPTY `domeFlatFiles` ALONE WOULD
    # ALSO HOLD IF THE LOOKUP WERE DELETED OR MOVED BACK INSIDE THE SOXS BRANCH.
    assert _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT") in [_filters(**call) for call in inputFrames.calls]


def test_soxs_calibrate_frame_set_calibrates_the_dome_flats_it_finds(
    log: Any,
) -> None:
    """A SOXS set carrying dome flats calibrates them and records their names, so the lookup keeps its purpose."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="VIS", inst="soxs")
    bias = _calib_frame(np.full((3, 3), 1.0))
    bias.header["MJDOBS"] = 0.0
    domeFlat = _calib_frame(np.full((3, 3), 7.0))
    domeFlat.header["MJDOBS"] = 1.0
    inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_VIS"): _Collection(["bias_pre.fits"], [bias]),
            _filters(PRO_CATG="MASTER_DARK_VIS"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="IMAGE"): _Collection([], []),
            _filters(DPR_TYPE="DARK", DPR_TECH="IMAGE"): _Collection([], []),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["dome_pre.fits"], [domeFlat]),
        }
    )
    recipe.inputFrames = inputFrames
    recipe.detrend = lambda **k: k["inputFrame"].copy()

    # ACT
    calibrated, dcalibrated, qcalibrated, domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert len(domecalibrated) == 1
    assert calibrated == dcalibrated == qcalibrated == []
    assert recipe.domeFlatFiles == ["dome.fits"]


def test_x_shooter_calibrate_frame_set_raises_file_not_found_when_no_flats_are_given(
    log: Any,
) -> None:
    """With no flat frames of any lamp, an X-Shooter call reports the missing input, not a name error."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="VIS", inst="xsh")
    recipe.inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_VIS"): _Collection([], []),
            _filters(PRO_CATG="MASTER_DARK_VIS"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,DFLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,QFLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
        }
    )
    recipe.detrend = lambda **k: k["inputFrame"].copy()

    # ACT / ASSERT
    with pytest.raises(FileNotFoundError, match="needs flat-frames as input"):
        recipe.calibrate_frame_set()


def test_soxs_falls_back_to_the_nearest_raw_dark_when_no_master_or_off_lamp_dark_exists(
    log: Any,
) -> None:
    """With no master dark and no off-lamp dark, SOXS falls back to raw `DARK`/`IMAGE` frames."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="NIR", inst="soxs")
    darkEarly = _calib_frame(np.full((3, 3), 2.0))
    darkEarly.header["MJDOBS"] = 5.0
    darkLate = _calib_frame(np.full((3, 3), 3.0))
    darkLate.header["MJDOBS"] = 15.0
    flat = _calib_frame(np.full((3, 3), 10.0))
    flat.header["MJDOBS"] = 14.0
    recipe.inputFrames = _Collections(
        {
            _filters(DPR_TYPE="DARK", DPR_TECH="IMAGE"): _Collection(
                ["dark-a.fits", "dark-b.fits"], [darkEarly, darkLate]
            ),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["flat_pre.fits"], [flat]),
            _filters(DPR_TYPE="FLAT,LAMP", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
        }
    )
    detrendCalls: list[dict[str, Any]] = []

    def detrend(**kwargs: Any) -> CCDData:
        detrendCalls.append(kwargs)
        return kwargs["inputFrame"].subtract(kwargs["dark"])

    recipe.detrend = detrend

    # ACT
    calibrated, dcalibrated, qcalibrated, domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert dcalibrated == qcalibrated == domecalibrated == []
    assert len(calibrated) == 1
    np.testing.assert_allclose(calibrated[0].data, 7.0)
    assert len(detrendCalls) == 1
    assert detrendCalls[0]["master_bias"] is None
    assert detrendCalls[0]["dark"] is darkLate


def test_soxs_dark_detrends_and_records_every_flat_set(
    log: Any,
) -> None:
    """A dark-carrying reduction retains every lamp set and matches each frame to its nearest dark."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="NIR", inst="soxs")
    darkEarly = _calib_frame(np.full((3, 3), 2.0))
    darkEarly.header["MJDOBS"] = 5.0
    darkLate = _calib_frame(np.full((3, 3), 3.0))
    darkLate.header["MJDOBS"] = 15.0

    flat = _calib_frame(np.full((3, 3), 10.0))
    flat.header["MJDOBS"] = 6.0
    dflat = _calib_frame(np.full((3, 3), 20.0))
    dflat.header["MJDOBS"] = 14.0
    qflat = _calib_frame(np.full((3, 3), 30.0))
    qflat.header["MJDOBS"] = 7.0
    domeflat = _calib_frame(np.full((3, 3), 40.0))
    domeflat.header["MJDOBS"] = 13.0

    recipe.inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_DARK_NIR"): _Collection(["dark-a.fits", "dark-b.fits"], [darkEarly, darkLate]),
            _filters(DPR_TYPE="FLAT,LAMP", DPR_TECH="ECHELLE,SLIT"): _Collection(["flat_pre.fits"], [flat]),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection(["dflat_pre.fits"], [dflat]),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection(["qflat_pre.fits"], [qflat]),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["dome_pre.fits"], [domeflat]),
        }
    )
    detrendCalls: list[dict[str, Any]] = []

    def detrend(**kwargs: Any) -> CCDData:
        detrendCalls.append(kwargs)
        return kwargs["inputFrame"].subtract(kwargs["dark"])

    recipe.detrend = detrend

    # ACT
    calibratedSets = recipe.calibrate_frame_set()

    # ASSERT
    assert [len(frames) for frames in calibratedSets] == [1, 1, 1, 1]
    assert [call["dark"] for call in detrendCalls] == [darkEarly, darkLate, darkEarly, darkLate]
    assert recipe.calibratedFlatFiles == ["flat.fits"]
    assert recipe.dFlatFiles == ["dflat.fits"]
    assert recipe.qFlatFiles == ["qflat.fits"]
    assert recipe.domeFlatFiles == ["dome.fits"]


def test_soxs_falls_back_to_bias_only_subtraction_when_no_dark_exists_at_all(
    log: Any,
) -> None:
    """With no master, off-lamp, or raw dark, `darkCollection` is `None` and only bias is subtracted."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="NIR", inst="soxs")
    bias = _calib_frame(np.full((3, 3), 1.0))
    bias.header["MJDOBS"] = 0.0
    flat = _calib_frame(np.full((3, 3), 10.0))
    flat.header["MJDOBS"] = 14.0
    recipe.inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_NIR"): _Collection(["bias_pre.fits"], [bias]),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["flat_pre.fits"], [flat]),
            _filters(DPR_TYPE="FLAT,LAMP", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
        }
    )
    detrendCalls: list[dict[str, Any]] = []

    def detrend(**kwargs: Any) -> CCDData:
        detrendCalls.append(kwargs)
        return kwargs["inputFrame"].copy()

    recipe.detrend = detrend

    # ACT
    calibrated, dcalibrated, qcalibrated, domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert dcalibrated == qcalibrated == domecalibrated == []
    assert len(calibrated) == 1
    assert len(detrendCalls) == 1
    assert detrendCalls[0]["master_bias"] is bias
    assert detrendCalls[0]["dark"] is None


def test_nir_flat_lookup_falls_back_to_the_second_filter_when_the_first_finds_nothing(
    log: Any,
) -> None:
    """`FLAT,LAMP` is tried first; when it finds nothing, `LAMP,FLAT` is used instead."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="NIR", inst="soxs")
    bias = _calib_frame(np.full((3, 3), 1.0))
    bias.header["MJDOBS"] = 0.0
    flat = _calib_frame(np.full((3, 3), 10.0))
    flat.header["MJDOBS"] = 1.0
    recipe.inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_NIR"): _Collection(["bias_pre.fits"], [bias]),
            _filters(DPR_TYPE="FLAT,LAMP", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="LAMP,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["flat_pre.fits"], [flat]),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
        }
    )
    recipe.detrend = lambda **k: k["inputFrame"].copy()

    # ACT
    calibrated, _dcalibrated, _qcalibrated, _domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert len(calibrated) == 1
    assert recipe.calibratedFlatFiles == ["flat.fits"]


def test_soxs_uvb_vis_bias_subtracts_dome_flats_into_the_fourth_return_list(
    log: Any,
) -> None:
    """With a bias, no dark, and dome flats, dome flats land in the fourth return value."""
    # ARRANGE
    recipe = _calib_recipe(log, arm="VIS", inst="soxs")
    bias = _calib_frame(np.full((3, 3), 1.0))
    bias.header["MJDOBS"] = 0.0
    domeflat = _calib_frame(np.full((3, 3), 30.0))
    domeflat.header["MJDOBS"] = 1.0
    recipe.inputFrames = _Collections(
        {
            _filters(PRO_CATG="MASTER_BIAS_VIS"): _Collection(["bias_pre.fits"], [bias]),
            _filters(LAMP2="Deut_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(LAMP1="Qth_Lamp", DPR_TECH="ECHELLE,SLIT"): _Collection([], []),
            _filters(DPR_TYPE="DOME,FLAT", DPR_TECH="ECHELLE,SLIT"): _Collection(["dome_pre.fits"], [domeflat]),
        }
    )
    detrendCalls: list[dict[str, Any]] = []

    def detrend(**kwargs: Any) -> CCDData:
        detrendCalls.append(kwargs)
        return kwargs["inputFrame"].copy()

    recipe.detrend = detrend

    # ACT
    calibrated, dcalibrated, qcalibrated, domecalibrated = recipe.calibrate_frame_set()

    # ASSERT
    assert calibrated == []
    assert dcalibrated == []
    assert qcalibrated == []
    assert len(domecalibrated) == 1
    assert detrendCalls[0]["master_bias"] is bias
    assert detrendCalls[0]["dark"] is None
    assert recipe.domeFlatFiles == ["dome.fits"]
