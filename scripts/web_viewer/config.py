"""Configuration for the KM-GBF eight-action + continuous Target 4 viewer.

Python workflow files live in ``scripts/web_viewer``. Generated map assets and
country statistics live in ``docs``. Environment variables can override every
machine-specific path without editing this file.
"""

from __future__ import annotations

import os
from pathlib import Path

WORKFLOW_ROOT = Path(__file__).resolve().parent
REPO_ROOT = WORKFLOW_ROOT.parents[1]

ANALYSIS_ROOT = Path(
    os.environ.get(
        "KMGBF_ANALYSIS_ROOT",
        "/capacity/occr_davin/mguzman/P1/Connectivity/approach2/"
        "kmgbf_memberwise_filtered_t4_v2_calibrated_180_"
        "8_actions_crosscutting",
    )
).expanduser().resolve()

DOCS = Path(os.environ.get("KMGBF_WEB_DOCS", REPO_ROOT / "docs")).expanduser().resolve()
WEB_DATA_DIR = DOCS / "data"
WEB_PNG_DIR = DOCS / "data_png"
WEB_BOUNDARY_DIR = DOCS / "data_boundaries"
WEB_COUNTRY_DIR = DOCS / "country_stats"

ANALYTICAL_BOUNDARY_FILENAME = "ne_10m_admin_0_countries_8857_validated.geojson"
DISPLAY_BOUNDARY_FILENAME = "ne_10m_admin_0_countries_8857_display.geojson"
COUNTRY_BOUNDARIES = Path(
    os.environ.get(
        "KMGBF_COUNTRY_BOUNDARIES",
        WEB_BOUNDARY_DIR / ANALYTICAL_BOUNDARY_FILENAME,
    )
).expanduser().resolve()

SCHEMA_VERSION = "4.2.0"
POSTPROCESSING_VERSION = "eight_actions_crosscutting"
OUTPUT_ARCHIVE_NAME = "kmgbf_member_scores_8_actions_crosscutting.npz"
CROSSCUTTING_MANIFEST_NAME = "eight_action_crosscutting_manifest.json"

EXPECTED_MEMBER_COUNT = 180
EXPECTED_COUNTRY_FEATURES = 258
EXPECTED_CALIBRATION_VERSION = 4
EXPECTED_SCORER_VERSION = "filtered_t4_proportional_decline_v2"
EXPECTED_CALIBRATION_METHOD = (
    "exact positive-only pooled target-specific empirical mid-rank ECDF"
)

SSPS = ("ssp126", "ssp370", "ssp585")
RADII = (6, 14, 20)
SSP_LABELS = {
    "ssp126": "SSP1-2.6",
    "ssp370": "SSP3-7.0",
    "ssp585": "SSP5-8.5",
}
RADIUS_LABELS = {6: "300 km", 14: "700 km", 20: "1,000 km"}

# Target 4 is intentionally absent from the conservation competition.
MANAGEMENT_ACTION_CODES = (1, 21, 8, 10, 31, 32, 33, 34)
TARGET4_CODE = 4
NO_POSITIVE_CODE = 0
TIE_CODE = 97
NODATA_UINT8 = 255
ALL_PRIMARY_CODES = (NO_POSITIVE_CODE, *MANAGEMENT_ACTION_CODES, TIE_CODE)
SOURCE_POLICY_CODES = (1, 21, 4, 8, 10, 31, 32, 33, 34)

ACTION_LABELS = {
    0: "No conservation action identified",
    1: "T1 · Spatial planning in vulnerable landscapes",
    21: "T2 · Restore vertebrate-relevant degraded landscapes",
    8: "T8 · Promote climate adaptation",
    10: "T10 · Enhance sustainability in agricultural landscapes",
    31: "T3.1 · Protect diverse, well-connected and climate-resilient landscapes",
    32: "T3.2 · Protect landscapes important for connectivity",
    33: "T3.3 · Support existing PA/OECM under climate vulnerability",
    34: "T3.4 · Safeguard existing PA/OECM under land-use pressure",
    97: "Unresolved modal-action tie",
}
TARGET4_LABEL = "T4 · Threatened-species conservation importance"

ACTION_COLORS = {
    0: "#B8B8B8",
    1: "#D55E00",
    21: "#009E73",
    8: "#CC79A7",
    10: "#E5C000",
    31: "#56B4E9",
    32: "#006D77",
    33: "#6F4C9B",
    34: "#8C564B",
    97: "#303030",
}
TARGET4_COLOR = "#0072B2"

COUNTRY_FIELDS = (
    "ADMIN",
    "NAME",
    "ISO_A3",
    "INCOME_GRP",
    "CONTINENT",
    "SUBREGION",
    "REGION_WB",
)

# Natural Earth uses -99 in ISO_A3 for a small number of otherwise valid Admin-0
# records. ADM0_A3 is retained as the stable viewer key so all 258 validated
# features can participate in selection, display, and country statistics.
COUNTRY_IDENTIFIER_FIELDS = (
    "ADM0_A3",
    "ISO_A3",
    "ISO_A3_EH",
    "SOV_A3",
)

AGREEMENT_CLASSES = (
    ("low", "Low agreement", 0.0, 40.0, "#FEE8C8"),
    ("moderate", "Moderate agreement", 40.0, 60.0, "#FDBB84"),
    ("high", "High agreement", 60.0, 80.0, "#E34A33"),
    ("very_high", "Very high agreement", 80.0, 100.000001, "#7F0000"),
)

TARGET4_DIAGNOSTICS = {
    "target4_current_importance": {
        "file": "target4_current_importance_ensemble_mean_0_100.tif",
        "title": "Current conservation importance",
        "palette": "blues",
        "units": "score",
        "description": (
            "Relative importance for currently declining CR, EN, VU "
            "and NT vertebrates."
        ),
    },
    "target4_decline_magnitude": {
        "file": "target4_decline_magnitude_ensemble_mean_0_100.tif",
        "title": "Projected richness decline",
        "palette": "magma",
        "units": "%",
        "description": (
            "Mean projected proportional decline in risk-weighted "
            "richness."
        ),
    },
    "target4_decline_breadth": {
        "file": "target4_decline_breadth_ensemble_mean_0_100.tif",
        "title": "Vertebrate groups with projected decline",
        "palette": "teal",
        "units": "%",
        "description": (
            "Percentage of assessed vertebrate groups projected to "
            "decline, averaged across ensemble members."
        ),
    },
}

CONTINUOUS_COPRIORITISATION_CSV = "continuous_t4_action_coprioritisation.csv"
MEMBERWISE_COPRIORITISATION_CSV = (
    "memberwise_continuous_t4_action_coprioritisation.csv"
)
MEMBERWISE_COPRIORITISATION_SUMMARY_CSV = (
    "memberwise_continuous_t4_action_coprioritisation_summary.csv"
)
