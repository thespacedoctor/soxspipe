"""Raw-frame rows of one complete X-Shooter calibration and science night, for the grouping tests (DY-2670)."""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from .dataframes import raw_frame_table

NIGHT_START_DATE = "2024-01-01"
FIRST_MJD = 60311.0
# MJD STEP BETWEEN TWO TEMPLATES, AND BETWEEN TWO EXPOSURES OF ONE TEMPLATE (A FEW MINUTES, AND A FEW SECONDS)
TEMPLATE_STEP = 0.01
EXPOSURE_STEP = 0.0001
STARE_TECH = "ECHELLE,SLIT,STARE"
NOD_TECH = "ECHELLE,SLIT,NODDING"
OFFSET_TECH = "ECHELLE,SLIT,OFFSET"
GENOFFSET_TECH = "ECHELLE,SLIT,GENOFFSET"
FLUX_STANDARD_NAME = "FEIGE110"
# THE SLIT EVERY X-SHOOTER FLUX STANDARD IS OBSERVED THROUGH, IN ALL THREE ARMS (`ESO INS OPTI3/4/5 NAME`)
WIDE_SLIT = "5.0x11"


@dataclass(frozen=True)
class _Template:
    """One template of one arm: the frames its exposures write, with the cards that make them one group."""

    arm: str
    dprType: str
    dprTech: str
    count: int
    slit: str = "1.0x11"
    lamp: str = "--"
    exptime: float = 10.0
    objectName: str = "--"
    hasOffFrames: bool = False
    nexp: int | None = None


# THE SLIT OF EACH ARM, AND THE PINHOLE THE ARC AND ORDER-DEFINITION TEMPLATES USE. EVERY TEMPLATE IS COMPLETE UNLESS
# IT SETS `nexp` (SEE `incomplete_template_frames`)
_SLIT_ARMS = {"UVB": "1.0x11", "VIS": "0.9x11", "NIR": "0.9x11"}
_PINHOLE = "Pin_row"


def _arm_templates(arm: str) -> list[_Template]:
    """Return the templates of one arm of the night, in the order they were taken."""
    slit = _SLIT_ARMS[arm]
    isNir = arm == "NIR"
    templates = [
        _Template(arm, "DARK" if isNir else "BIAS", "IMAGE", 3, slit="--", exptime=60.0 if isNir else 0.0),
        _Template(arm, "LAMP,FMTCHK", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=isNir),
        _Template(arm, "LAMP,WAVE", "ECHELLE,MULTI-PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=isNir),
    ]
    if arm == "UVB":
        templates += [
            _Template(arm, "LAMP,DORDERDEF", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="UVB_Low_D2"),
            _Template(arm, "LAMP,QORDERDEF", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="UVB_High"),
        ]
    else:
        flatLamp = "NIR_FF" if isNir else "VIS_FF"
        templates.append(
            _Template(arm, "LAMP,ORDERDEF", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp=flatLamp, hasOffFrames=isNir)
        )
    return templates + _flat_templates(arm, slit)


def _flat_templates(arm: str, slit: str) -> list[_Template]:
    """Return the slit flat templates of one arm, taken through ``slit``."""
    if arm == "UVB":
        return [
            _Template(arm, "LAMP,DFLAT", "ECHELLE,SLIT", 5, slit=slit, lamp="UVB_Low_D2", exptime=7.75),
            _Template(arm, "LAMP,QFLAT", "ECHELLE,SLIT", 5, slit=slit, lamp="UVB_High", exptime=19.32),
        ]
    isNir = arm == "NIR"
    flatLamp = "NIR_FF" if isNir else "VIS_FF"
    return [_Template(arm, "LAMP,FLAT", "ECHELLE,SLIT", 5, slit=slit, lamp=flatLamp, hasOffFrames=isNir)]


def _science_templates(arm: str) -> list[_Template]:
    """Return the standard-star, sky and object templates of one arm, one for each observing mode.

    The offset mode comes in its `OFFSET` technique and, to show that the X-Shooter map does not group them, in the
    SOXS `GENOFFSET` technique. The objects come in the `OBJECT` and `OBJECT,ASYNC` types.
    """
    slit = _SLIT_ARMS[arm]
    return [
        _Template(arm, "STD,FLUX", STARE_TECH, 2, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template(arm, "STD,FLUX", NOD_TECH, 4, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template(arm, "STD,FLUX", OFFSET_TECH, 2, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template(arm, "STD,TELLURIC", STARE_TECH, 2, slit=slit, objectName="HIP110573"),
        _Template(arm, "STD,TELLURIC", NOD_TECH, 4, slit=slit, objectName="HIP110573"),
        _Template(arm, "STD,TELLURIC", OFFSET_TECH, 2, slit=slit, objectName="HIP110573"),
        _Template(arm, "OBJECT", STARE_TECH, 2, slit=slit, objectName="AT2020xnd"),
        _Template(arm, "OBJECT", NOD_TECH, 4, slit=slit, objectName="AK-Sco"),
        _Template(arm, "OBJECT", OFFSET_TECH, 2, slit=slit, objectName="NGC985"),
        _Template(arm, "OBJECT,ASYNC", STARE_TECH, 2, slit=slit, objectName="SN2023ixf"),
        _Template(arm, "OBJECT,ASYNC", NOD_TECH, 4, slit=slit, objectName="V404-Cyg"),
        _Template(arm, "OBJECT,ASYNC", OFFSET_TECH, 2, slit=slit, objectName="NGC4151"),
        _Template(arm, "STD,FLUX", GENOFFSET_TECH, 2, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template(arm, "STD,TELLURIC", GENOFFSET_TECH, 2, slit=slit, objectName="HIP110573"),
        _Template(arm, "OBJECT", GENOFFSET_TECH, 2, slit=slit, objectName="NGC1068"),
        _Template(arm, "STD,SKY", STARE_TECH, 2, slit=slit, objectName="SKY-POS"),
        _Template(arm, "STD,SKY", NOD_TECH, 4, slit=slit, objectName="SKY-POS"),
        _Template(arm, "STD,SKY", OFFSET_TECH, 2, slit=slit, objectName="SKY-POS"),
    ]


def _template_frames(template: _Template, index: int, rawInstrument: str) -> pd.DataFrame:
    """Return the exposures of ``template``, which is the ``index``-th template of the night."""
    shared = raw_frame_table().iloc[0].to_dict()
    isScience = template.dprType.split(",")[0] in ("STD", "OBJECT")
    templateMjd = FIRST_MJD + index * TEMPLATE_STEP
    tplStart = f"2024-01-02T{index // 6:02d}:{(index % 6) * 10:02d}:00"
    onCount = template.count
    totalCount = onCount * 2 if template.hasOffFrames else onCount
    rows = []
    for exposure in range(totalCount):
        isOff = template.hasOffFrames and exposure % 2 == 1
        name = f"xsh-{index:02d}-{exposure:02d}-{template.arm}.fits"
        rows.append(
            {
                **shared,
                "eso seq arm": template.arm,
                "eso dpr catg": "SCIENCE" if isScience else "CALIB",
                "eso dpr tech": "IMAGE" if isOff else template.dprTech,
                "eso dpr type": template.dprType,
                "eso obs id": f"2002{index:04d}",
                "eso obs name": template.objectName if isScience else "Calibration",
                "eso obs targ name": template.objectName if isScience else "--",
                "object": template.objectName if isScience else template.dprType,
                "exptime": template.exptime,
                "binning": "1x1" if template.arm != "NIR" else "--",
                "rospeed": "fast" if template.arm != "NIR" else "--",
                "slit": template.slit,
                "slitmask": "--",
                "lamp": template.lamp,
                "gain": 1.75,
                "instrume": rawInstrument,
                "template": f"{rawInstrument}_{template.dprType}",
                "eso tpl name": f"{rawInstrument}_{template.dprType}",
                "eso tpl nexp": totalCount if template.nexp is None else template.nexp,
                "eso tpl expno": exposure + 1,
                "eso tpl start": tplStart,
                "file": name,
                "filepath": f"./raw/{NIGHT_START_DATE}/{name}",
                "date-obs": f"2024-01-02T{index // 6:02d}:{(index % 6) * 10:02d}:{exposure:02d}.000",
                "mjd-obs": templateMjd + exposure * EXPOSURE_STEP,
                "set_first_file": f"xsh-{index:02d}-00-{template.arm}.fits",
                "nir temp k": 0.0,
                "vis temp c": 0.0,
                "cp temp c": 0.0,
            }
        )
    return pd.DataFrame(rows)


def _night_frames(templates: list[_Template], rawInstrument: str, firstIndex: int = 0) -> pd.DataFrame:
    """Return the frames of ``templates``, taken in that order, the first being the ``firstIndex``-th of the night."""
    frames = [_template_frames(template, firstIndex + index, rawInstrument) for index, template in enumerate(templates)]
    return pd.concat(frames, ignore_index=True)


def xshooter_night_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return the raw frames of one night on all three arms, with every template complete.

    Each arm has a bias (a dark on the NIR), a format check, an order definition, flats, a multi-pinhole arc, and a
    flux standard, a telluric standard, a sky frame and an object in each of the stare, nodding and offset modes
    (the offset mode also with the SOXS `GENOFFSET` technique, which X-Shooter does not group, and the object also as
    `OBJECT,ASYNC`). The UVB has the D2 and QTH lamp flats and order definitions. The NIR lamp frames have their
    lamp-off partners. ``rawInstrument`` is the `INSTRUME` card: `XSHOOTER`, or `SHOOT` for the 2009 commissioning
    frames.
    """
    templates = [
        template for arm in ("UVB", "VIS", "NIR") for template in _arm_templates(arm) + _science_templates(arm)
    ]
    return _night_frames(templates, rawInstrument)


def xshooter_wide_slit_standard_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return the raw frames of one night on all three arms whose flux standard is on the wide slit, as a real one is.

    Each arm has the calibration templates of ``xshooter_night_frames``, a second set of flats and a stare flux
    standard through the wide slit (the flats the standard needs), and a stare object through the narrow slit. The
    object needs the response curve of the standard. ``rawInstrument`` is the `INSTRUME` card.
    """
    templates = [
        template
        for arm in ("UVB", "VIS", "NIR")
        for template in (
            *_arm_templates(arm),
            *_flat_templates(arm, WIDE_SLIT),
            _Template(arm, "STD,FLUX", STARE_TECH, 2, slit=WIDE_SLIT, objectName=FLUX_STANDARD_NAME),
            _Template(arm, "OBJECT", STARE_TECH, 2, slit=_SLIT_ARMS[arm], objectName="AT2020xnd"),
        )
    ]
    return _night_frames(templates, rawInstrument)


def xshooter_legacy_type_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return VIS frames of the frame types the 2019-2021 archive lacks but the v0.14.1 grouping knew.

    These are the `FLAT,LAMP` and `WAVE,LAMP` types, the `DOME,FLAT` type (which the X-Shooter map does not group),
    a single-pinhole `LAMP,WAVE` arc, and a flux standard whose type is `STD` alone, in each of the stare, nodding
    and offset modes. The flats and arcs have lamp-off `IMAGE` partners. A real VIS template has none (only the NIR
    does), but the VIS frames show where the `IMAGE` rows of each type are routed, because `prep` hides only the NIR
    ones from the groups.
    """
    slit = _SLIT_ARMS["VIS"]
    templates = [
        _Template("VIS", "FLAT,LAMP", "ECHELLE,SLIT", 5, slit=slit, lamp="VIS_FF", hasOffFrames=True),
        _Template("VIS", "FLAT,LAMP", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="VIS_FF", hasOffFrames=True),
        _Template("VIS", "DOME,FLAT", "ECHELLE,SLIT", 5, slit=slit, lamp="DOME"),
        _Template("VIS", "WAVE,LAMP", "ECHELLE,MULTI-PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=True),
        _Template("VIS", "WAVE,LAMP", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=True),
        _Template("VIS", "LAMP,WAVE", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=True),
        _Template("VIS", "STD", STARE_TECH, 2, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template("VIS", "STD", NOD_TECH, 4, slit=slit, objectName=FLUX_STANDARD_NAME),
        _Template("VIS", "STD", OFFSET_TECH, 2, slit=slit, objectName=FLUX_STANDARD_NAME),
    ]
    return _night_frames(templates, rawInstrument)


def soxs_lamp_off_frames() -> pd.DataFrame:
    """Return VIS frames of the SOXS lamp templates that have lamp-off `IMAGE` partners, to compare with X-Shooter.

    The SOXS flat and arc types are `LAMP,FLAT` and `LAMP,WAVE`. The frames have the shape of
    ``xshooter_legacy_type_frames``, so the two maps route the `IMAGE` rows of the same template shape.
    """
    slit = _SLIT_ARMS["VIS"]
    templates = [
        _Template("VIS", "LAMP,FLAT", "ECHELLE,SLIT", 5, slit=slit, lamp="VIS_FF", hasOffFrames=True),
        _Template("VIS", "LAMP,FLAT", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="VIS_FF", hasOffFrames=True),
        _Template("VIS", "LAMP,WAVE", "ECHELLE,MULTI-PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=True),
        _Template("VIS", "LAMP,WAVE", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="ThAr", hasOffFrames=True),
    ]
    return _night_frames(templates, "SOXS")


def incomplete_template_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return frames of templates that the archive download left incomplete (DY-2671).

    The templates declare more exposures (`ESO TPL NEXP`) than the workspace holds, as a real X-Shooter template does
    because its `NEXP` counts the exposures of every arm. They are, in the order taken: a UVB bias template with 4 of
    its 10 exposures, a VIS bias template with 2 of its 10, and a VIS flat template with 4 of its 5. ``rawInstrument``
    is the `INSTRUME` card, so ``"SOXS"`` gives the same shapes for the SOXS rule.
    """
    slit = _SLIT_ARMS["VIS"]
    templates = [
        _Template("UVB", "BIAS", "IMAGE", 4, slit="--", exptime=0.0, nexp=10),
        _Template("VIS", "BIAS", "IMAGE", 2, slit="--", exptime=0.0, nexp=10),
        _Template("VIS", "LAMP,FLAT", "ECHELLE,SLIT", 4, slit=slit, lamp="VIS_FF", nexp=5),
    ]
    return _night_frames(templates, rawInstrument)


def partial_bias_template_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return two partial VIS bias templates of one setup and night (DY-2671).

    Each template has 2 exposures and a `NEXP` of its own (6 and 8), and each is its own observation block, so no
    template reaches the minimum of 3 alone. Together they are one group of 4.
    """
    templates = [
        _Template("VIS", "BIAS", "IMAGE", 2, slit="--", exptime=0.0, nexp=6),
        _Template("VIS", "BIAS", "IMAGE", 2, slit="--", exptime=0.0, nexp=8),
    ]
    return _night_frames(templates, rawInstrument)


def repeated_object_template_frames(rawInstrument: str = "XSHOOTER") -> pd.DataFrame:
    """Return two stare templates of one object, setup and night that are separate observation blocks (DY-2671)."""
    slit = _SLIT_ARMS["VIS"]
    templates = [
        _Template("VIS", "OBJECT", STARE_TECH, 1, slit=slit, objectName="AT2020xnd", nexp=3),
        _Template("VIS", "OBJECT", STARE_TECH, 1, slit=slit, objectName="AT2020xnd", nexp=5),
    ]
    return _night_frames(templates, rawInstrument)


def vis_bias_template_frames(
    count: int, nexp: int, firstIndex: int = 0, rawInstrument: str = "XSHOOTER"
) -> pd.DataFrame:
    """Return one VIS bias template of ``count`` exposures that declares ``nexp``, the ``firstIndex``-th of the night.

    Two templates with different indexes are two observation blocks of one setup and night, with their own `NEXP`.
    """
    template = _Template("VIS", "BIAS", "IMAGE", count, slit="--", exptime=0.0, nexp=nexp)
    return _night_frames([template], rawInstrument, firstIndex)


def vis_stare_object_template_frames(
    count: int, nexp: int, firstIndex: int = 0, rawInstrument: str = "XSHOOTER"
) -> pd.DataFrame:
    """Return one VIS stare template of ``count`` exposures of one object, the ``firstIndex``-th of the night."""
    template = _Template("VIS", "OBJECT", STARE_TECH, count, slit=_SLIT_ARMS["VIS"], objectName="AT2020xnd", nexp=nexp)
    return _night_frames([template], rawInstrument, firstIndex)


D2_FLAT_EXPTIME = 7.75
QTH_FLAT_EXPTIME = 19.32


def lamp_flat_frames(
    arm: str = "UVB",
    d2Count: int = 5,
    qthCount: int = 5,
    isQthFirst: bool = False,
    firstIndex: int = 0,
    hasCalibrations: bool = True,
    rawInstrument: str = "XSHOOTER",
) -> pd.DataFrame:
    """Return the D2-lamp and QTH-lamp slit flats of one arm and night, as the X-Shooter UVB takes them (DY-2704).

    With ``hasCalibrations`` the frames start with a bias, a format check and the D2 and QTH order definitions, so
    the master-flat SOF can be completed. The D2 flats (``d2Count`` of them) come before the QTH flats
    (``qthCount``), or after them with ``isQthFirst``. A count of 0 leaves that lamp out. The first template is the
    ``firstIndex``-th of the night, so later calls can add frames to a prepared night.
    """
    slit = _SLIT_ARMS[arm]
    templates = []
    if hasCalibrations:
        templates += [
            _Template(arm, "BIAS", "IMAGE", 3, slit="--", exptime=0.0),
            _Template(arm, "LAMP,FMTCHK", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="ThAr"),
            _Template(arm, "LAMP,DORDERDEF", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="UVB_Low_D2"),
            _Template(arm, "LAMP,QORDERDEF", "ECHELLE,PINHOLE", 1, slit=_PINHOLE, lamp="UVB_High"),
        ]
    d2 = _Template(arm, "LAMP,DFLAT", "ECHELLE,SLIT", d2Count, slit=slit, lamp="UVB_Low_D2", exptime=D2_FLAT_EXPTIME)
    qth = _Template(arm, "LAMP,QFLAT", "ECHELLE,SLIT", qthCount, slit=slit, lamp="UVB_High", exptime=QTH_FLAT_EXPTIME)
    flats = [qth, d2] if isQthFirst else [d2, qth]
    templates += [flat for flat in flats if flat.count]
    return _night_frames(templates, rawInstrument, firstIndex)


def split_nod_template_frames(
    exptimes: dict[str, tuple[float, ...]],
    dprType: str = "OBJECT",
    dprTech: str = NOD_TECH,
    rawInstrument: str = "XSHOOTER",
    hasCalibrations: bool = False,
) -> pd.DataFrame:
    """Return one template whose frames have the given exposure times on each arm, in order (DY-2702).

    ``exptimes`` maps an arm to the exposure time of each of its frames. The arms are one run of the template, as on a
    real night: they share the observation block and the template start.
    With ``hasCalibrations`` the calibration templates of each arm follow, so a standard-star SOF can be completed.
    """
    # `prep` IGNORES A FLUX STANDARD WHOSE NAME IT DOES NOT KNOW
    objectName = FLUX_STANDARD_NAME if dprType == "STD,FLUX" else "J0256-2137"
    arms = []
    if hasCalibrations:
        calibrations = [template for arm in exptimes for template in _arm_templates(arm)]
        arms.append(_night_frames(calibrations, rawInstrument, firstIndex=1))
    for arm, armExptimes in exptimes.items():
        template = _Template(arm, dprType, dprTech, len(armExptimes), slit=_SLIT_ARMS[arm], objectName=objectName)
        arms.append(_template_frames(template, 0, rawInstrument).assign(exptime=list(armExptimes)))
    return pd.concat(arms, ignore_index=True)
