"""Routing and frame-writing builders that the recipe orchestration tests share (DY-2367).

A ``RouteCollection`` stands in for the ``ImageFileCollection`` of a recipe and returns fixed files for each filter.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from tests.factories.dataframes import product_table
from tests.factories.frames import synthetic_ccd


@dataclass
class RouteCollection:
    """Route image-collection filters to deterministic temporary files."""

    routes: dict[frozenset[tuple[str, object]], list[str]]
    activePaths: list[str] | None = None
    calls: list[tuple[str, dict[str, object]]] = field(default_factory=list)

    def files_filtered(
        self,
        *,
        include_path: bool,
        **filters: object,
    ) -> list[str]:
        self.calls.append(("files_filtered", filters))
        if self.activePaths is not None:
            return list(self.activePaths)
        return list(self.routes.get(frozenset(filters.items()), []))

    def filter(self, **filters: object) -> RouteCollection:
        self.calls.append(("filter", filters))
        return RouteCollection(
            routes=self.routes,
            activePaths=list(self.routes.get(frozenset(filters.items()), [])),
            calls=self.calls,
        )


def route(**filters: object) -> frozenset[tuple[str, object]]:
    """Return the key of a route, naming each filter by the header keyword the recipe's keyword lookup gives it."""
    return frozenset((keyword(alias), value) for alias, value in filters.items())


def write_prepared_frame(
    destination: Path,
    *,
    seed: int,
    headerOverrides: dict[str, object],
) -> Path:
    frame = synthetic_ccd(
        seed=seed,
        prepared=True,
        headerOverrides=headerOverrides,
    )
    hdus = frame.to_hdu(hdu_mask="QUAL", hdu_uncertainty="ERRS")
    hdus[0].name = "FLUX"
    hdus.writeto(destination)
    return destination


def empty_products() -> pd.DataFrame:
    return product_table().iloc[0:0].copy()


def keyword(keyword: str) -> str:
    return {
        "DATE_OBS": "DATE-OBS",
        "NOD_CUMULATIVE_OFFSETY": "ESO SEQ CUMOFF Y",
        "OFFSET_RA": "HIERARCH ESO SEQ FIXOFF RA",
        "OFFSET_DEC": "HIERARCH ESO SEQ FIXOFF DEC",
        "NOD_JITTER_BOX": "ESO SEQ JITTER WIDTH",
        "TPL_START": "ESO TPL START",
        "TPL_ID": "ESO TPL ID",
        "TPL_EXPNO": "ESO TPL EXPNO",
        "DPR_TECH": "ESO DPR TECH",
        "DPR_TYPE": "ESO DPR TYPE",
        "AIRMASS_START": "ESO TEL AIRM START",
        "AIRMASS_END": "ESO TEL AIRM END",
        "SEQ_EXPTIME": "ESO DET SEQ1 EXPTIME",
        "MJDOBS": "MJD-OBS",
        "OBS_ID": "ESO OBS ID",
        "OBS_PROG_ID": "ESO OBS PROG ID",
        "DET_DIT": "ESO DET SEQ1 DIT",
        "DET_NDIT": "ESO DET NDIT",
        "TEL_TARG_ALPHA": "ESO TEL TARG ALPHA",
        "TEL_TARG_DELTA": "ESO TEL TARG DELTA",
    }.get(keyword, keyword)
