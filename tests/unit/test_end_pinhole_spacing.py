"""DY-2713: end-pinhole detections that break the pinhole spacing are rejected from the multi-pinhole fit.

When an end pinhole of the multi-pinhole mask is vignetted in an order, its spot is missing or cut. Its detection window
then latches onto the neighbouring pinhole, or measures a truncated spot whose centroid is pulled towards the slit
centre. Those detections sit several pixels off the model and inflate the residual scatter so much that the sigma clip
keeps them.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.create_dispersion_map import create_dispersion_map
from soxspipe.commonutils.end_pinhole_spacing import flag_off_spacing_end_pinholes
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT

pytestmark = pytest.mark.unit

PINHOLE_SPACING = 4.9
SLIT_CENTRE = 300.0
SET_COUNT = 12


def _line_table(order: int = 2, observedShift: dict[int, float] | None = None, sets: int = SET_COUNT) -> pd.DataFrame:
    """Return 9-pinhole sets whose detections sit on the predicted pattern.

    ``observedShift`` moves the detection of a slit index along the slit, in pinhole spacings, in every set.
    """
    observedShift = observedShift or {}
    rows = []
    for setIndex in range(sets):
        for slitIndex in range(9):
            predictedX = SLIT_CENTRE + (slitIndex - 4) * PINHOLE_SPACING
            rows.append(
                {
                    "wavelength": 500.0 + setIndex,
                    "order": order,
                    "slit_index": slitIndex,
                    "detector_x_shifted": predictedX,
                    "detector_y_shifted": 100.0 + 10 * setIndex,
                    "observed_x": predictedX + observedShift.get(slitIndex, 0.0) * PINHOLE_SPACING + 0.05,
                    "observed_y": 100.0 + 10 * setIndex,
                }
            )
    return pd.DataFrame(rows)


def test_keeps_every_detection_of_an_unvignetted_pattern():
    # ARRANGE
    lines = _line_table()

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert not flagged.any()


def test_rejects_end_detections_latched_onto_the_neighbouring_pinhole():
    # ARRANGE: THE TOP PINHOLE IS MISSING, SO ITS WINDOW FINDS THE SPOT OF SLIT INDEX 7 ONE SPACING BELOW
    lines = _line_table(observedShift={8: -1.0})

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert flagged.sum() == SET_COUNT
    assert set(lines.loc[flagged, "slit_index"]) == {8}


def test_rejects_truncated_end_detections_pulled_towards_the_slit_centre():
    # ARRANGE: A HALF-CUT SPOT AT THE BOTTOM END, ITS CENTROID 0.4 SPACINGS INSIDE THE PREDICTED POSITION
    lines = _line_table(observedShift={0: 0.4})

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert set(lines.loc[flagged, "slit_index"]) == {0}
    assert flagged.sum() == SET_COUNT


def test_keeps_an_end_detection_within_the_spacing_tolerance():
    # ARRANGE: A SMALL CENTROID ERROR AT THE END IS NOT A VIGNETTED PINHOLE
    lines = _line_table(observedShift={8: -0.1, 0: 0.1})

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert not flagged.any()


def test_does_not_judge_an_end_whose_neighbour_breaks_the_spacing():
    # ARRANGE: THE NEIGHBOUR ITSELF IS OFF, SO THE END-TO-NEIGHBOUR DISTANCE SAYS NOTHING ABOUT THE END
    lines = _line_table(observedShift={7: 0.5})

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert not flagged.any()


def test_rejects_only_the_off_spacing_detections_of_a_vignetted_end():
    # ARRANGE: 9 OF THE 12 SETS LATCH AT THE TOP; THE OTHER 3 FIND THE FAINT REAL SPOT
    lines = _line_table()
    latched = (lines["slit_index"] == 8) & (lines["wavelength"] >= 503.0)
    lines.loc[latched, "observed_x"] -= PINHOLE_SPACING

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert (flagged == latched.to_numpy()).all()


def test_leaves_an_unvignetted_end_with_a_minority_of_off_spacing_detections_alone():
    # ARRANGE: HALF OF THE SETS OFF IS NOT MORE THAN HALF, SO THE END IS NOT VIGNETTED
    lines = _line_table()
    latched = (lines["slit_index"] == 8) & (lines["wavelength"] < 506.0)
    lines.loc[latched, "observed_x"] -= PINHOLE_SPACING

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert not flagged.any()


def test_does_not_judge_an_end_with_too_few_sets():
    # ARRANGE
    lines = _line_table(observedShift={8: -1.0}, sets=9)

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert not flagged.any()


def test_never_flags_undetected_or_duplicated_rows():
    # ARRANGE: A SET WITH NO TOP DETECTION, AND A SET WHOSE TOP ROW IS DUPLICATED
    lines = _line_table(observedShift={8: -1.0})
    lines.loc[(lines["wavelength"] == 500.0) & (lines["slit_index"] == 8), "observed_x"] = np.nan
    duplicate = lines.loc[(lines["wavelength"] == 501.0) & (lines["slit_index"] == 8)]
    lines = pd.concat([lines, duplicate], ignore_index=True)

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert flagged.sum() == SET_COUNT - 2
    assert not flagged[lines["wavelength"].isin([500.0, 501.0]).to_numpy()].any()


def test_judges_each_order_separately():
    # ARRANGE: ORDER 2 LATCHES AT THE TOP, ORDER 3 IS CLEAN
    lines = pd.concat([_line_table(order=2, observedShift={8: -1.0}), _line_table(order=3)], ignore_index=True)

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines)

    # ASSERT
    assert set(lines.loc[flagged, "order"]) == {2}
    assert flagged.sum() == SET_COUNT


def test_reads_the_axis_it_is_given():
    # ARRANGE: THE SLIT RUNS ALONG Y
    lines = _line_table(observedShift={8: -1.0}).rename(
        columns={
            "detector_x_shifted": "detector_y_shifted",
            "detector_y_shifted": "detector_x_shifted",
            "observed_x": "observed_y",
            "observed_y": "observed_x",
        }
    )

    # ACT
    flagged = flag_off_spacing_end_pinholes(lines, axis="y")

    # ASSERT
    assert flagged.sum() == SET_COUNT


def test_returns_an_empty_flag_array_for_an_empty_table():
    # ACT
    flagged = flag_off_spacing_end_pinholes(_line_table().iloc[0:0])

    # ASSERT
    assert flagged.shape == (0,)


def _mapper(arm: str) -> create_dispersion_map:
    """Return a SOXS multi-pinhole mapper with only what the rejection step reads."""
    mapper = create_dispersion_map.__new__(create_dispersion_map)
    mapper.log = logging.getLogger(__name__)
    mapper.arm = arm
    mapper.inst = SOXS_INSTRUMENT
    mapper.axisA = "x"
    mapper.firstGuessMap = "first_guess.fits"
    return mapper


def test_vis_spatial_solution_turns_off_spacing_end_detections_into_missing_lines():
    # ARRANGE
    lines = _line_table(observedShift={8: -1.0})

    # ACT
    result = _mapper("VIS")._reject_off_spacing_end_pinholes(lines)

    # ASSERT
    isTop = result["slit_index"] == 8
    assert result.loc[isTop, ["observed_x", "observed_y"]].isna().all().all()
    assert result.loc[~isTop, ["observed_x", "observed_y"]].notna().all().all()
    assert lines["observed_x"].notna().all()


def test_rejection_leaves_the_nir_and_single_pinhole_tables_unchanged():
    # ARRANGE
    lines = _line_table(observedShift={8: -1.0})
    singlePinholeMapper = _mapper("VIS")
    singlePinholeMapper.firstGuessMap = False

    # ACT
    nirResult = _mapper("NIR")._reject_off_spacing_end_pinholes(lines)
    singleResult = singlePinholeMapper._reject_off_spacing_end_pinholes(lines)

    # ASSERT
    pd.testing.assert_frame_equal(nirResult, lines)
    pd.testing.assert_frame_equal(singleResult, lines)
