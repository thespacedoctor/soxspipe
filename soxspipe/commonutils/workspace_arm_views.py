#!/usr/bin/env python
"""
*the per-arm raw and product views of the workspace database, built from one definition*

The workspace database holds a `raw_<stage>_<arm>_<recipe>` view of the raw frames and a
`product_<stage>_<arm>_<recipe>` view of the product frames for each recipe of each arm. No reduction code reads them:
they let a person browse the frames of one arm and one recipe in a SQLite viewer. This module defines them once for the
three arms (VIS, NIR and UVB), so the packaged template `soxspipe/resources/soxspipe.db` and `soxspipe prep` add the
same views and an arm cannot drift from another.

The UVB arm is the same kind of detector as VIS, so its views are the VIS views with the arm name changed. NIR sorts
without the `binning` and `rospeed` keys, which only a CCD has.

This module imports nothing from soxspipe, so any module can import it without creating an import cycle.

Author
: David Young

Date Created
: December 7, 2026
"""

from __future__ import annotations

import sqlite3
from typing import NamedTuple

# THE ARMS THAT HAVE VIEWS, AND THE ARMS THAT ARE CCDS (THEY SORT BY `binning` AND `rospeed`)
ARMS = ("VIS", "NIR", "UVB")
CCD_ARMS = ("VIS", "UVB")
NIR_ARMS = ("NIR",)
CCD_SORT_KEYS = ("binning", "rospeed")

# THE FINAL SORT KEY OF EVERY VIEW. IT IS A QUOTED STRING, SO SQLITE TREATS IT AS A CONSTANT AND SORTS BY NOTHING; THE
# TEMPLATE HAS ALWAYS HAD IT THIS WAY AND THE VIEWS ARE KEPT AS THEY WERE
FINAL_SORT_KEY = "'mjd-obs'"

DPR_TYPE_STD = "\"eso dpr type\" = 'STD,FLUX'"
DPR_CATG_SCIENCE = "\"eso dpr catg\" = 'SCIENCE'"


class _RecipeViews(NamedTuple):
    """*the raw and product views of one recipe, for the arms that have them*"""

    stage: int
    name: str
    recipe: str
    productArms: tuple[str, ...]
    rawCondition: str
    rawArms: tuple[str, ...]
    rawKeys: tuple[str, ...] = ()
    productKeys: tuple[str, ...] = ()
    isRawSortedByBinning: bool = True
    isProductSortedByBinning: bool = True


def _tech(technique: str, operator: str = "=") -> str:
    return f"\"eso dpr tech\" {operator} '{technique}'"


_ALL = ARMS
_RECIPE_VIEWS = (
    _RecipeViews(1, "mbias", "mbias", CCD_ARMS, "\"eso dpr type\" = 'BIAS'", CCD_ARMS),
    _RecipeViews(2, "mdark", "mdark", NIR_ARMS, "\"eso dpr type\" = 'DARK'", NIR_ARMS),
    _RecipeViews(
        3,
        "dsol",
        "disp_solution",
        _ALL,
        f"\"eso dpr type\" = 'LAMP,WAVE' and {_tech('ECHELLE,PINHOLE')}",
        _ALL,
    ),
    _RecipeViews(
        4,
        "order_centre",
        "order_centres",
        _ALL,
        f"\"eso dpr type\" = 'LAMP,FLAT' and {_tech('ECHELLE,PINHOLE')}",
        _ALL,
    ),
    _RecipeViews(
        5,
        "mflat",
        "mflat",
        _ALL,
        f"\"eso dpr type\" = 'LAMP,FLAT' and {_tech('ECHELLE,PINHOLE', '!=')}",
        NIR_ARMS,
        rawKeys=("slitmask",),
        productKeys=("slitmask",),
    ),
    _RecipeViews(
        6,
        "ssol",
        "spat_solution",
        _ALL,
        f"\"eso dpr type\" = 'LAMP,WAVE' and {_tech('ECHELLE,MULTI-PINHOLE')}",
        _ALL,
    ),
    *(
        _RecipeViews(
            7,
            f"{mode}_std",
            f"{mode}_std",
            _ALL,
            f"{DPR_TYPE_STD} and {_tech(f'ECHELLE,SLIT,{technique}')}",
            _ALL,
            productKeys=("slitmask",),
            isRawSortedByBinning=False,
        )
        for mode, technique in (("nod", "NODDING"), ("offset", "OFFSET"), ("stare", "STARE"))
    ),
    *(
        _RecipeViews(
            stage,
            f"{mode}_science",
            f"{mode}_obj",
            _ALL,
            f"{DPR_CATG_SCIENCE} and {_tech(f'ECHELLE,SLIT,{technique}')}",
            _ALL,
            isRawSortedByBinning=False,
            isProductSortedByBinning=False,
        )
        for stage, mode, technique in ((8, "nod", "NODDING"), (8, "stare", "STARE"), (9, "offset", "OFFSET"))
    ),
)


def _view_sql(name: str, table: str, condition: str, keys: tuple[str, ...]) -> str:
    """*the `CREATE VIEW` statement of one view of ``table``, sorted by ``keys`` and then by the final sort key*"""
    sortKeys = ", ".join((*keys, FINAL_SORT_KEY))
    return f"CREATE VIEW `{name}` as \nselect * from {table} where {condition} order by {sortKeys}"


def arm_view_sql(arm: str) -> dict[str, str]:
    """*the `CREATE VIEW` statements of the raw and product views of one arm*

    **Key Arguments:**

    - ``arm`` -- one of `ARMS` (`VIS`, `NIR` or `UVB`)

    **Return:**

    - ``views`` -- the view names, each with the statement that creates it, in the text the database stores

    **Raises:**

    - ``ValueError`` -- when ``arm`` is not one of `ARMS`
    """
    if arm not in ARMS:
        raise ValueError(f"no workspace views for the arm `{arm}`; the arms are {', '.join(ARMS)}")
    views = {}
    armCondition = f"\"eso seq arm\" = '{arm}'"
    isCcd = arm in CCD_ARMS
    for spec in _RECIPE_VIEWS:
        rawPrefix = CCD_SORT_KEYS if isCcd and spec.isRawSortedByBinning else ()
        productPrefix = CCD_SORT_KEYS if isCcd and spec.isProductSortedByBinning else ()
        tag = f"{spec.stage:02d}_{arm.lower()}_{spec.name}"
        if arm in spec.rawArms:
            name = f"raw_{tag}"
            condition = f"{armCondition} and {spec.rawCondition}"
            views[name] = _view_sql(name, "raw_frames", condition, (*rawPrefix, *spec.rawKeys))
        if arm in spec.productArms:
            name = f"product_{tag}"
            condition = f"{armCondition} and recipe = '{spec.recipe}'"
            views[name] = _view_sql(name, "product_frames", condition, (*productPrefix, *spec.productKeys))
    return views


def ensure_arm_views(cursor: sqlite3.Cursor) -> None:
    """*create the raw and product views of every arm that the workspace database does not have*

    A view that is already there is left as it is, so a workspace made from an older template gains the missing views
    and no workspace is rebuilt.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    for arm in ARMS:
        for statement in arm_view_sql(arm).values():
            cursor.execute(statement.replace("CREATE VIEW", "CREATE VIEW IF NOT EXISTS", 1))
