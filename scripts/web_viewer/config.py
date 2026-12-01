#!/usr/bin/env python3

"""Configuration for the versioned KM-GBF Target 4 v2 country viewer."""

from __future__ import annotations

import os
from pathlib import Path


# ---------------------------------------------------------------------
# WORKFLOW AND ANALYSIS PATHS
# ---------------------------------------------------------------------

WORKFLOW_ROOT = Path(__file__).resolve().parent

REPOSITORY_ROOT = Path(
    os.environ.get(
        "KMGBF_REPOSITORY_ROOT",
        "/capacity/occr_davin/mguzman/P1/Connectivity/"
        "kmgbf_EEgrid_github",
    )
).expanduser().resolve()

DOCS = Path(
    os.environ.get(
        "KMGBF_WEB_DOCS",
        str(REPOSITORY_ROOT / "docs"),
    )
).expanduser().resolve()

ANALYSIS_ROOT = Path(
    os.environ.get(
        "KMGBF_ANALYSIS_ROOT",
        "/capacity/occr_davin/mguzman/P1/Connectivity/approach2/"
        "kmgbf_memberwise_filtered_t4_v2_calibrated_180",
    )
).expanduser().resolve()

COUNTRY_BOUNDARIES = Path(
    os.environ.get(
        "KMGBF_COUNTRY_BOUNDARIES",
        "/capacity/occr_davin/mguzman/P1/Connectivity/"
        "kmgbf_EEgrid_github/docs/data_boundaries/"
        "ne_110m_admin_0_countries_8857.geojson",
    )
).expanduser().resolve()


# ---------------------------------------------------------------------
# GENERATED WEB DIRECTORIES
# ---------------------------------------------------------------------

WEB_DATA_DIR = DOCS / "data"
WEB_PNG_DIR = DOCS / "data_png"
WEB_BOUNDARY_DIR = DOCS / "data_boundaries"
WEB_COUNTRY_DIR = DOCS / "country_stats"


# ---------------------------------------------------------------------
# ANALYSIS IDENTITY
# ---------------------------------------------------------------------

SCHEMA_VERSION = "2.0.0"

EXPECTED_MEMBER_COUNT = 180
EXPECTED_CALIBRATION_VERSION = 4
EXPECTED_SCORER_VERSION = "filtered_t4_proportional_decline_v2"

EXPECTED_CALIBRATION_METHOD = (
    "exact positive-only pooled target-specific empirical mid-rank ECDF"
)


# ---------------------------------------------------------------------
# ENSEMBLE DIMENSIONS
# ---------------------------------------------------------------------

SSPS = (
    "ssp126",
    "ssp370",
    "ssp585",
)

RADII = (
    6,
    14,
    20,
)

SSP_LABELS = {
    "ssp126": "SSP1-2.6",
    "ssp370": "SSP3-7.0",
    "ssp585": "SSP5-8.5",
}

RADIUS_LABELS = {
    6: "300 km",
    14: "700 km",
    20: "1,000 km",
}


# ---------------------------------------------------------------------
# STRATEGIC ACTIONS
# ---------------------------------------------------------------------

ACTION_CODES = (
    1,
    21,
    4,
    8,
    10,
    31,
    32,
    33,
    34,
)

NO_POSITIVE_CODE = 0
TIE_CODE = 97

ALL_PRIMARY_CODES = (
    NO_POSITIVE_CODE,
    *ACTION_CODES,
    TIE_CODE,
)

ACTION_LABELS = {
    0: "No positive action score",
    1: "T1 · Spatial planning in vulnerable landscapes",
    21: "T2 · Restore vertebrate-relevant degraded landscapes",
    4: "T4 · Support recovery of declining threatened vertebrates",
    8: "T8 · Promote climate adaptation",
    10: "T10 · Enhance sustainability in agricultural landscapes",
    31: (
        "T3.1 · Protect diverse, well-connected and "
        "climate-resilient landscapes"
    ),
    32: "T3.2 · Protect landscapes important for connectivity",
    33: "T3.3 · Support existing PA/OECMs under climate vulnerability",
    34: "T3.4 · Safeguard existing PA/OECMs under land-use pressure",
    97: "Unresolved modal-action tie",
}


# Colour-blind-conscious action palette. Target 4 uses a distinct dark blue.
ACTION_COLORS = {
    0: "#B8B8B8",
    1: "#D55E00",
    21: "#009E73",
    4: "#0072B2",
    8: "#CC79A7",
    10: "#E5C000",
    31: "#56B4E9",
    32: "#006D77",
    33: "#6F4C9B",
    34: "#8C564B",
    97: "#303030",
}


# ---------------------------------------------------------------------
# COUNTRY ATTRIBUTES
# ---------------------------------------------------------------------

COUNTRY_FIELDS = (
    "ADMIN",
    "NAME",
    "ISO_A3",
    "INCOME_GRP",
    "CONTINENT",
    "SUBREGION",
    "REGION_WB",
)


# ---------------------------------------------------------------------
# ENSEMBLE-AGREEMENT CLASSES
# ---------------------------------------------------------------------

# Agreement is the share of available ensemble members supporting the
# modal result. These classes summarise ensemble support, not probability.
AGREEMENT_CLASSES = (
    (
        "low",
        "Low agreement",
        0.0,
        40.0,
        "#FEE8C8",
    ),
    (
        "moderate",
        "Moderate agreement",
        40.0,
        60.0,
        "#FDBB84",
    ),
    (
        "high",
        "High agreement",
        60.0,
        80.0,
        "#E34A33",
    ),
    (
        "very_high",
        "Very high agreement",
        80.0,
        100.000001,
        "#7F0000",
    ),
)


# ---------------------------------------------------------------------
# TARGET 4 DIAGNOSTICS
# ---------------------------------------------------------------------

TARGET4_DIAGNOSTICS = {
    "target4_current_importance": {
        "file": "target4_current_importance_ensemble_mean_0_100.tif",
        "title": (
            "T4 current extinction-risk-weighted "
            "threatened-species importance"
        ),
        "palette": "blues",
    },
    "target4_decline_magnitude": {
        "file": "target4_decline_magnitude_ensemble_mean_0_100.tif",
        "title": (
            "T4 projected proportional decline in "
            "severity-weighted richness"
        ),
        "palette": "magma",
    },
    "target4_decline_breadth": {
        "file": "target4_decline_breadth_ensemble_mean_0_100.tif",
        "title": "T4 taxonomic breadth of projected decline",
        "palette": "teal",
    },
    "target4_raw_score": {
        "file": "target4_raw_score_ensemble_mean_0_100.tif",
        "title": "T4 raw competing action score",
        "palette": "t4",
    },
}


# ---------------------------------------------------------------------
# DIRECTORY CREATION
# ---------------------------------------------------------------------

for directory in (
    DOCS,
    WEB_DATA_DIR,
    WEB_PNG_DIR,
    WEB_BOUNDARY_DIR,
    WEB_COUNTRY_DIR,
):
    directory.mkdir(
        parents=True,
        exist_ok=True,
    )
