#!/usr/bin/env python3
"""Build the versioned KM-GBF Target 4 v2 web catalogue and country statistics.

The workflow exports the nine-action calibrated products, copies the supplied
EPSG:8857 country boundaries, and derives fractional-area-weighted national
summaries for every SSP × connectivity radius. Country overlap fractions are
estimated by configurable sub-cell supersampling in the Equal Earth projection.
Selection percentages and agreement are ensemble summaries, not probabilities.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import rasterio
from affine import Affine
from rasterio.features import geometry_window, rasterize
from rasterio.windows import Window
from shapely.geometry import mapping, shape

from config import (
    ACTION_CODES,
    ACTION_COLORS,
    ACTION_LABELS,
    AGREEMENT_CLASSES,
    ALL_PRIMARY_CODES,
    ANALYSIS_ROOT,
    COUNTRY_BOUNDARIES,
    COUNTRY_FIELDS,
    DOCS,
    EXPECTED_CALIBRATION_METHOD,
    EXPECTED_CALIBRATION_VERSION,
    EXPECTED_MEMBER_COUNT,
    EXPECTED_SCORER_VERSION,
    RADII,
    RADIUS_LABELS,
    SCHEMA_VERSION,
    SSPS,
    SSP_LABELS,
    TARGET4_DIAGNOSTICS,
)

BOUNDARY_FILENAME = "ne_110m_admin_0_countries_8857.geojson"


@dataclass(frozen=True)
class Country:
    """One country and the attributes exposed by the viewer."""

    properties: dict
    geometry: object

    @property
    def iso3(self) -> str:
        return str(self.properties["ISO_A3"])

    @property
    def name(self) -> str:
        return str(self.properties.get("ADMIN") or self.properties.get("NAME"))


@dataclass(frozen=True)
class CountryWeights:
    """Sparse fractional cell coverage for one country on the analysis grid."""

    rows: np.ndarray
    cols: np.ndarray
    fractions: np.ndarray


@dataclass(frozen=True)
class GridDefinition:
    crs: str
    transform: Affine
    width: int
    height: int


class NumpyJSONEncoder(json.JSONEncoder):
    """Serialise NumPy scalar values without losing JSON compatibility."""

    def default(self, value):  # noqa: D401
        if isinstance(value, np.integer):
            return int(value)
        if isinstance(value, np.floating):
            return float(value)
        if isinstance(value, np.ndarray):
            return value.tolist()
        return super().default(value)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument("--countries", type=Path, default=COUNTRY_BOUNDARIES)
    parser.add_argument("--docs", type=Path, default=DOCS)
    parser.add_argument(
        "--supersample",
        type=int,
        default=8,
        help="Linear sub-cell sampling factor for national area fractions.",
    )
    parser.add_argument(
        "--no-cog",
        action="store_true",
        help="Copy GeoTIFFs instead of using gdal_translate to create COGs.",
    )
    return parser.parse_args(argv)


def read_json(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return value


def validate_analysis_identity(root: Path) -> dict:
    """Refuse stale eight-action or pre-v2 Target 4 results."""
    manifest_path = root / "calibration" / "calibration_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)
    manifest = read_json(manifest_path)
    expected_codes = list(ACTION_CODES)
    checks = {
        "calibration_version": (
            manifest.get("calibration_version"),
            EXPECTED_CALIBRATION_VERSION,
        ),
        "method": (manifest.get("method"), EXPECTED_CALIBRATION_METHOD),
        "expected_scorer_version": (
            manifest.get("expected_scorer_version"),
            EXPECTED_SCORER_VERSION,
        ),
        "policy_codes": (manifest.get("policy_codes"), expected_codes),
        "competing_action_count": (
            manifest.get("competing_action_count"),
            len(ACTION_CODES),
        ),
    }
    for field, (observed, expected) in checks.items():
        if observed != expected:
            raise ValueError(
                f"{manifest_path}: {field}={observed!r}; expected {expected!r}"
            )
    if manifest.get("calibration_rebuilt_for_target4_proportional_decline_v2") is not True:
        raise ValueError(f"{manifest_path}: Target 4 v2 rebuild flag is not true")

    counts = {}
    for ssp in SSPS:
        for radius in RADII:
            group = f"{ssp}_rad{radius}"
            metadata_path = root / group / "metadata.json"
            if not metadata_path.is_file():
                raise FileNotFoundError(metadata_path)
            metadata = read_json(metadata_path)
            required = {
                "ssp": ssp,
                "radius_pixels": radius,
                "member_count": EXPECTED_MEMBER_COUNT,
                "calibration_version": EXPECTED_CALIBRATION_VERSION,
                "calibration_method": EXPECTED_CALIBRATION_METHOD,
                "target4_policy_code": 4,
                "competing_action_count": len(ACTION_CODES),
                "same_calibration_for_all_ssps_and_radii": True,
                "calibration_rebuilt_for_target4_proportional_decline_v2": True,
            }
            for field, expected in required.items():
                observed = metadata.get(field)
                if observed != expected:
                    raise ValueError(
                        f"{metadata_path}: {field}={observed!r}; expected {expected!r}"
                    )
            counts[group] = int(metadata["member_count"])
    return {
        "ensembleSize": EXPECTED_MEMBER_COUNT,
        "calibrationVersion": EXPECTED_CALIBRATION_VERSION,
        "calibrationMethod": EXPECTED_CALIBRATION_METHOD,
        "scorerVersion": EXPECTED_SCORER_VERSION,
        "groupMemberCounts": counts,
    }


def load_countries(path: Path) -> tuple[dict, list[Country]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    collection = read_json(path)
    if collection.get("type") != "FeatureCollection":
        raise ValueError(f"{path}: expected a GeoJSON FeatureCollection")
    crs_text = json.dumps(collection.get("crs", {})).upper()
    if "8857" not in crs_text:
        raise ValueError(f"{path}: country boundaries must declare EPSG:8857")

    countries = []
    seen = set()
    for index, feature in enumerate(collection.get("features", [])):
        properties = feature.get("properties") or {}
        missing = [name for name in COUNTRY_FIELDS if name not in properties]
        if missing:
            raise ValueError(f"{path}: feature {index} lacks {missing}")
        iso3 = str(properties.get("ISO_A3") or "").strip()
        if not iso3 or iso3 == "-99":
            continue
        if iso3 in seen:
            raise ValueError(f"{path}: duplicate ISO_A3 {iso3}")
        geometry = shape(feature.get("geometry"))
        if geometry.is_empty:
            continue
        if not geometry.is_valid:
            geometry = geometry.buffer(0)
        if geometry.is_empty:
            continue
        selected = {field: properties.get(field) for field in COUNTRY_FIELDS}
        countries.append(Country(selected, geometry))
        seen.add(iso3)

    countries.sort(key=lambda item: item.name)
    if not countries:
        raise ValueError(f"{path}: no usable country features")
    return collection, countries


def export_raster(source: Path, destination: Path, use_cog: bool) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() or destination.is_symlink():
        destination.unlink()
    if use_cog and shutil.which("gdal_translate"):
        subprocess.run(
            [
                "gdal_translate",
                "-q",
                "-of",
                "COG",
                "-co",
                "COMPRESS=DEFLATE",
                "-co",
                "OVERVIEWS=AUTO",
                str(source),
                str(destination),
            ],
            check=True,
        )
    else:
        shutil.copy2(source, destination)


def add_layer(
    layers: list[dict],
    source: Path,
    output_name: str,
    title: str,
    kind: str,
    group: str,
    ssp: str,
    radius: int,
    data_dir: Path,
    use_cog: bool,
    required: bool = True,
    **extra,
) -> None:
    if not source.is_file():
        if required:
            raise FileNotFoundError(source)
        print(f"SKIP optional layer: {source}")
        return
    export_raster(source, data_dir / output_name, use_cog)
    layer = {
        "file": f"data/{output_name}",
        "title": title,
        "kind": kind,
        "group": group,
        "ssp": ssp,
        "radius": radius,
    }
    layer.update(extra)
    layers.append(layer)


def build_layers(
    root: Path,
    data_dir: Path,
    use_cog: bool,
) -> list[dict]:
    layers: list[dict] = []
    for ssp in SSPS:
        for radius in RADII:
            folder = root / f"{ssp}_rad{radius}"
            print(f"EXPORT {ssp} rad{radius}")
            add_layer(
                layers,
                folder / "kmgbf_modal_priority.tif",
                f"priority_{ssp}_rad{radius}.tif",
                "Modal strategic action",
                "categorical",
                "priority",
                ssp,
                radius,
                data_dir,
                use_cog,
                metric="modal_priority",
            )
            add_layer(
                layers,
                folder / "kmgbf_modal_priority_agreement_percent.tif",
                f"modal_agreement_{ssp}_rad{radius}.tif",
                "Modal-action ensemble agreement",
                "continuous",
                "priority",
                ssp,
                radius,
                data_dir,
                use_cog,
                min=0,
                max=100,
                units="% of available ensemble members",
                palette="agreement",
                metric="modal_agreement",
            )
            add_layer(
                layers,
                folder / "kmgbf_mean_winning_margin_fixed_pooled_calibrated.tif",
                f"winning_margin_{ssp}_rad{radius}.tif",
                "Mean calibrated winning margin",
                "continuous",
                "priority_diagnostics",
                ssp,
                radius,
                data_dir,
                use_cog,
                min=0,
                max=100,
                units="calibrated percentile points",
                palette="plasma",
                metric="winning_margin",
            )
            add_layer(
                layers,
                folder / "available_member_count.tif",
                f"available_members_{ssp}_rad{radius}.tif",
                "Available ensemble members",
                "continuous",
                "priority_diagnostics",
                ssp,
                radius,
                data_dir,
                use_cog,
                min=0,
                max=EXPECTED_MEMBER_COUNT,
                units="members",
                palette="viridis",
                metric="available_member_count",
            )

            for code in ACTION_CODES:
                label = ACTION_LABELS[code]
                add_layer(
                    layers,
                    folder / f"policy_selection_percent_code{code}.tif",
                    f"selection_code{code}_{ssp}_rad{radius}.tif",
                    f"{label} · ensemble selection",
                    "continuous",
                    "selection",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    action=code,
                    min=0,
                    max=100,
                    units="% of available ensemble members",
                    palette=f"action_{code}",
                    metric="ensemble_selection",
                )
                add_layer(
                    layers,
                    folder
                    / f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif",
                    f"calibrated_score_code{code}_{ssp}_rad{radius}.tif",
                    f"{label} · mean calibrated score",
                    "continuous",
                    "calibrated_scores",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    action=code,
                    min=0,
                    max=100,
                    units="empirical percentile",
                    palette="plasma",
                    metric="mean_calibrated_score",
                )

            for code in (0, 97):
                add_layer(
                    layers,
                    folder / f"policy_selection_percent_code{code}.tif",
                    f"selection_code{code}_{ssp}_rad{radius}.tif",
                    f"{ACTION_LABELS[code]} · ensemble share",
                    "continuous",
                    "priority_diagnostics",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    action=code,
                    min=0,
                    max=100,
                    units="% of available ensemble members",
                    palette="agreement",
                    metric="ensemble_selection",
                )

            for metric, definition in TARGET4_DIAGNOSTICS.items():
                add_layer(
                    layers,
                    folder / definition["file"],
                    f"{metric}_{ssp}_rad{radius}.tif",
                    definition["title"],
                    "continuous",
                    "target4",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    action=4,
                    min=0,
                    max=100,
                    units="ensemble mean, 0–100",
                    palette=definition["palette"],
                    metric=metric,
                )

            connectivity = {
                "impeded": "Impeded connectivity",
                "diffuse": "Diffuse connectivity",
                "channelized": "Channelised connectivity",
                "intensified": "Intensified connectivity",
                "concentrated": "Concentrated connectivity",
            }
            for name, title in connectivity.items():
                add_layer(
                    layers,
                    folder / f"connectivity_{name}_agreement_percent.tif",
                    f"connectivity_{name}_{ssp}_rad{radius}.tif",
                    f"{title} · ensemble agreement",
                    "continuous",
                    "connectivity",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    required=False,
                    min=0,
                    max=100,
                    units="% of available ensemble members",
                    palette="agreement",
                    metric="connectivity_agreement",
                )

            target2 = (
                (
                    "target2_mean_recovery_score.tif",
                    "target2_recovery",
                    "Projected secondary-land recovery score",
                    1,
                    "ylgn",
                ),
                (
                    "target2_mean_recovery_alignment_index.tif",
                    "target2_recovery_alignment",
                    "Restoration priority–recovery alignment",
                    100,
                    "ylgn",
                ),
                (
                    "target2_mean_restoration_gap_index.tif",
                    "target2_restoration_gap",
                    "Restoration priority gap",
                    100,
                    "magma",
                ),
            )
            for filename, metric, title, maximum, palette in target2:
                add_layer(
                    layers,
                    folder / filename,
                    f"{metric}_{ssp}_rad{radius}.tif",
                    title,
                    "continuous",
                    "target2",
                    ssp,
                    radius,
                    data_dir,
                    use_cog,
                    required=False,
                    min=0,
                    max=maximum,
                    units="index",
                    palette=palette,
                    metric=metric,
                )
    return layers


def grid_definition(path: Path) -> GridDefinition:
    with rasterio.open(path) as source:
        crs = source.crs.to_string() if source.crs else ""
        if crs.upper() != "EPSG:8857":
            raise ValueError(f"{path}: expected EPSG:8857, found {crs!r}")
        return GridDefinition(crs, source.transform, source.width, source.height)


def component_geometries(geometry) -> Iterable[object]:
    if geometry.geom_type == "Polygon":
        yield geometry
    elif geometry.geom_type == "MultiPolygon":
        yield from geometry.geoms
    elif hasattr(geometry, "geoms"):
        for part in geometry.geoms:
            yield from component_geometries(part)
    else:
        raise ValueError(f"Unsupported country geometry type: {geometry.geom_type}")


def fractional_country_weights(
    dataset: rasterio.io.DatasetReader,
    country: Country,
    supersample: int,
) -> CountryWeights:
    """Rasterise polygon components at sub-cell resolution into sparse weights."""
    accumulated: dict[tuple[int, int], float] = defaultdict(float)
    full_window = Window(0, 0, dataset.width, dataset.height)

    for component in component_geometries(country.geometry):
        try:
            window = geometry_window(dataset, [mapping(component)], pad_x=0, pad_y=0)
        except Exception:
            continue
        window = window.intersection(full_window)
        row0 = max(0, int(math.floor(window.row_off)))
        col0 = max(0, int(math.floor(window.col_off)))
        row1 = min(dataset.height, int(math.ceil(window.row_off + window.height)))
        col1 = min(dataset.width, int(math.ceil(window.col_off + window.width)))
        height, width = row1 - row0, col1 - col0
        if height <= 0 or width <= 0:
            continue
        clipped = Window(col0, row0, width, height)
        base_transform = rasterio.windows.transform(clipped, dataset.transform)
        high_transform = base_transform * Affine.scale(1.0 / supersample)
        high = rasterize(
            [(mapping(component), 1)],
            out_shape=(height * supersample, width * supersample),
            transform=high_transform,
            fill=0,
            dtype="uint8",
            all_touched=False,
        )
        fractions = high.reshape(
            height, supersample, width, supersample
        ).mean(axis=(1, 3))
        local_rows, local_cols = np.nonzero(fractions > 0)
        for local_row, local_col in zip(local_rows.tolist(), local_cols.tolist()):
            key = (row0 + local_row, col0 + local_col)
            accumulated[key] = min(
                1.0,
                accumulated[key] + float(fractions[local_row, local_col]),
            )

    if not accumulated:
        return CountryWeights(
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.float32),
        )
    keys = sorted(accumulated)
    rows = np.asarray([key[0] for key in keys], dtype=np.int32)
    cols = np.asarray([key[1] for key in keys], dtype=np.int32)
    fractions = np.asarray([accumulated[key] for key in keys], dtype=np.float32)
    return CountryWeights(rows, cols, fractions)


def read_array(path: Path, expected: GridDefinition) -> np.ndarray:
    if not path.is_file():
        raise FileNotFoundError(path)
    with rasterio.open(path) as source:
        observed = GridDefinition(
            source.crs.to_string() if source.crs else "",
            source.transform,
            source.width,
            source.height,
        )
        if observed != expected:
            raise ValueError(f"{path}: raster grid differs from the reference grid")
        band = source.read(1, masked=True)
    return np.asarray(band.astype("float32").filled(np.nan), dtype=np.float32)


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float | None:
    valid = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not np.any(valid):
        return None
    return float(np.average(values[valid], weights=weights[valid]))


def weighted_quantile(
    values: np.ndarray,
    weights: np.ndarray,
    quantile: float,
) -> float | None:
    valid = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not np.any(valid):
        return None
    values = values[valid]
    weights = weights[valid]
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights) - 0.5 * weights
    cumulative /= np.sum(weights)
    return float(np.interp(quantile, cumulative, values))


def rounded(value: float | None, digits: int = 4) -> float | None:
    return None if value is None or not np.isfinite(value) else round(float(value), digits)


def summarise_country(
    country: Country,
    weights: CountryWeights,
    arrays: Mapping[str, np.ndarray],
    ssp: str,
    radius: int,
    cell_area_km2: float,
) -> dict:
    row = {field: country.properties.get(field) for field in COUNTRY_FIELDS}
    row.update(
        {
            "ssp": ssp,
            "ssp_label": SSP_LABELS[ssp],
            "radius": radius,
            "radius_label": RADIUS_LABELS[radius],
        }
    )
    if weights.fractions.size == 0:
        row.update(
            {
                "valid_analysed_area_km2": 0.0,
                "valid_analysed_cells": 0,
                "valid_analysed_equivalent_cells": 0.0,
                "portfolio": [],
                "leading_action_code": None,
                "leading_action_label": None,
                "modal_agreement": {},
                "action_metrics": {},
                "target4": {},
            }
        )
        return row

    rr, cc = weights.rows, weights.cols
    fractions = weights.fractions.astype(np.float64)
    available = arrays["available_member_count"][rr, cc]
    analysed = np.isfinite(available) & (available > 0) & (fractions > 0)
    valid_weight = np.where(analysed, fractions, 0.0)
    valid_fraction_sum = float(np.sum(valid_weight))
    valid_area = valid_fraction_sum * cell_area_km2
    row["valid_analysed_area_km2"] = rounded(valid_area, 2)
    row["valid_analysed_cells"] = int(np.count_nonzero(analysed))
    row["valid_analysed_equivalent_cells"] = rounded(valid_fraction_sum, 3)

    modal = arrays["modal_priority"][rr, cc]
    portfolio = []
    denominator = float(np.sum(valid_weight[np.isfinite(modal)]))
    shares = {}
    for code in ALL_PRIMARY_CODES:
        numerator = float(np.sum(valid_weight[np.isclose(modal, code, equal_nan=False)]))
        share = 100.0 * numerator / denominator if denominator > 0 else 0.0
        shares[code] = share
        portfolio.append(
            {
                "code": code,
                "label": ACTION_LABELS[code],
                "area_km2": rounded(numerator * cell_area_km2, 2),
                "area_percent": rounded(share, 4),
            }
        )
    portfolio.sort(key=lambda item: (-item["area_percent"], str(item["code"])))
    row["portfolio"] = portfolio
    row["code0_area_percent"] = rounded(shares[0], 4)
    row["tie_area_percent"] = rounded(shares[97], 4)

    action_shares = {code: shares[code] for code in ACTION_CODES}
    leading = max(action_shares, key=action_shares.get) if denominator > 0 else None
    row["leading_action_code"] = leading
    row["leading_action_label"] = ACTION_LABELS[leading] if leading is not None else None
    row["leading_action_modal_area_percent"] = (
        rounded(action_shares[leading], 4) if leading is not None else None
    )

    agreement = arrays["modal_agreement"][rr, cc]
    agreement_weights = np.where(analysed & np.isfinite(agreement), fractions, 0.0)
    class_summaries = []
    class_denominator = float(np.sum(agreement_weights))
    for key, label, minimum, maximum, colour in AGREEMENT_CLASSES:
        in_class = (
            np.isfinite(agreement)
            & (agreement >= minimum)
            & (agreement < maximum)
        )
        class_weight = float(np.sum(agreement_weights[in_class]))
        class_summaries.append(
            {
                "key": key,
                "label": label,
                "colour": colour,
                "area_percent": rounded(
                    100.0 * class_weight / class_denominator
                    if class_denominator > 0
                    else 0.0,
                    4,
                ),
            }
        )
    dominant_class = max(class_summaries, key=lambda item: item["area_percent"])
    row["modal_agreement"] = {
        "mean_percent": rounded(weighted_mean(agreement, agreement_weights), 4),
        "p25_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.25), 4),
        "median_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.50), 4),
        "p75_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.75), 4),
        "dominant_class": dominant_class["key"] if class_denominator > 0 else None,
        "classes": class_summaries,
    }

    action_metrics = {}
    for code in ACTION_CODES:
        selection = arrays[f"selection_{code}"][rr, cc]
        score = arrays[f"calibrated_score_{code}"][rr, cc]
        action_metrics[str(code)] = {
            "code": code,
            "label": ACTION_LABELS[code],
            "modal_area_percent": rounded(shares[code], 4),
            "mean_selection_percent": rounded(
                weighted_mean(selection, np.where(analysed, fractions, 0.0)), 4
            ),
            "mean_calibrated_score": rounded(
                weighted_mean(score, np.where(analysed, fractions, 0.0)), 4
            ),
        }
    row["action_metrics"] = action_metrics
    selection_leader = max(
        ACTION_CODES,
        key=lambda code: action_metrics[str(code)]["mean_selection_percent"]
        if action_metrics[str(code)]["mean_selection_percent"] is not None
        else -1,
    )
    row["leading_selection_action_code"] = selection_leader
    row["leading_selection_action_label"] = ACTION_LABELS[selection_leader]

    diagnostics = {}
    for metric in TARGET4_DIAGNOSTICS:
        values = arrays[metric][rr, cc]
        diagnostics[metric] = rounded(
            weighted_mean(values, np.where(analysed, fractions, 0.0)), 4
        )
    t4 = action_metrics["4"]
    row["target4"] = {
        "modal_area_percent": t4["modal_area_percent"],
        "mean_selection_percent": t4["mean_selection_percent"],
        "mean_calibrated_score": t4["mean_calibrated_score"],
        **diagnostics,
    }
    return row


def load_group_arrays(folder: Path, grid: GridDefinition) -> dict[str, np.ndarray]:
    paths = {
        "modal_priority": folder / "kmgbf_modal_priority.tif",
        "modal_agreement": folder / "kmgbf_modal_priority_agreement_percent.tif",
        "available_member_count": folder / "available_member_count.tif",
    }
    for code in ACTION_CODES:
        paths[f"selection_{code}"] = folder / f"policy_selection_percent_code{code}.tif"
        paths[f"calibrated_score_{code}"] = (
            folder / f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif"
        )
    for metric, definition in TARGET4_DIAGNOSTICS.items():
        paths[metric] = folder / definition["file"]
    return {name: read_array(path, grid) for name, path in paths.items()}


def write_country_outputs(
    root: Path,
    countries: list[Country],
    country_dir: Path,
    supersample: int,
) -> dict:
    reference_path = root / f"{SSPS[0]}_rad{RADII[0]}" / "kmgbf_modal_priority.tif"
    grid = grid_definition(reference_path)
    if supersample < 1 or supersample > 32:
        raise ValueError("--supersample must be between 1 and 32")

    with rasterio.open(reference_path) as reference:
        weights = {
            country.iso3: fractional_country_weights(reference, country, supersample)
            for country in countries
        }
    determinant = abs(
        grid.transform.a * grid.transform.e - grid.transform.b * grid.transform.d
    )
    cell_area_km2 = determinant / 1_000_000.0

    records_by_iso: dict[str, list[dict]] = {country.iso3: [] for country in countries}
    all_records: list[dict] = []
    for ssp in SSPS:
        for radius in RADII:
            print(f"SUMMARISE COUNTRIES {ssp} rad{radius}")
            folder = root / f"{ssp}_rad{radius}"
            arrays = load_group_arrays(folder, grid)
            for country in countries:
                record = summarise_country(
                    country,
                    weights[country.iso3],
                    arrays,
                    ssp,
                    radius,
                    cell_area_km2,
                )
                records_by_iso[country.iso3].append(record)
                all_records.append(record)
            arrays.clear()

    by_iso_dir = country_dir / "by_iso"
    by_iso_dir.mkdir(parents=True, exist_ok=True)
    for country in countries:
        payload = {
            "schemaVersion": SCHEMA_VERSION,
            "country": country.properties,
            "records": records_by_iso[country.iso3],
        }
        (by_iso_dir / f"{country.iso3}.json").write_text(
            json.dumps(payload, cls=NumpyJSONEncoder, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )

    index = [
        {
            **country.properties,
            "stats": f"country_stats/by_iso/{country.iso3}.json",
            "record_count": len(records_by_iso[country.iso3]),
        }
        for country in countries
    ]
    (country_dir / "country_index.json").write_text(
        json.dumps(
            {
                "schemaVersion": SCHEMA_VERSION,
                "countries": index,
                "defaultCountry": "KEN" if "KEN" in records_by_iso else countries[0].iso3,
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )

    csv_path = country_dir / "all_country_statistics.csv"
    fieldnames = list(COUNTRY_FIELDS) + [
        "ssp",
        "ssp_label",
        "radius",
        "radius_label",
        "valid_analysed_area_km2",
        "valid_analysed_cells",
        "valid_analysed_equivalent_cells",
        "leading_action_code",
        "leading_action_label",
        "leading_action_modal_area_percent",
        "leading_selection_action_code",
        "leading_selection_action_label",
        "code0_area_percent",
        "tie_area_percent",
        "modal_agreement_mean_percent",
        "modal_agreement_median_percent",
    ]
    for code in ACTION_CODES:
        fieldnames.extend(
            [
                f"code{code}_modal_area_percent",
                f"code{code}_mean_selection_percent",
                f"code{code}_mean_calibrated_score",
            ]
        )
    fieldnames.extend(TARGET4_DIAGNOSTICS)
    for key, *_ in AGREEMENT_CLASSES:
        fieldnames.append(f"agreement_class_{key}_area_percent")

    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in all_records:
            flat = {field: record.get(field) for field in COUNTRY_FIELDS}
            for field in fieldnames:
                if field in record and not isinstance(record[field], (dict, list)):
                    flat[field] = record[field]
            flat["modal_agreement_mean_percent"] = record["modal_agreement"].get("mean_percent")
            flat["modal_agreement_median_percent"] = record["modal_agreement"].get("median_percent")
            for code in ACTION_CODES:
                metrics = record["action_metrics"].get(str(code), {})
                for metric in (
                    "modal_area_percent",
                    "mean_selection_percent",
                    "mean_calibrated_score",
                ):
                    flat[f"code{code}_{metric}"] = metrics.get(metric)
            for metric in TARGET4_DIAGNOSTICS:
                flat[metric] = record["target4"].get(metric)
            for item in record["modal_agreement"].get("classes", []):
                flat[f"agreement_class_{item['key']}_area_percent"] = item["area_percent"]
            writer.writerow(flat)

    metadata = {
        "schemaVersion": SCHEMA_VERSION,
        "recordCount": len(all_records),
        "countryCount": len(countries),
        "groupsPerCountry": len(SSPS) * len(RADII),
        "projection": "EPSG:8857 Equal Earth",
        "areaWeighting": (
            f"Fractional raster-cell coverage estimated with {supersample}×{supersample} "
            "sub-cell sampling in the equal-area EPSG:8857 projection."
        ),
        "cellAreaKm2": cell_area_km2,
        "agreementInterpretation": (
            "Percentage of available ensemble members supporting the modal result; "
            "an ensemble summary, not a probability."
        ),
        "selectionInterpretation": (
            "Percentage of available ensemble members selecting an action; an "
            "ensemble summary, not a probability."
        ),
        "agreementClasses": [
            {
                "key": key,
                "label": label,
                "minimum": minimum,
                "maximumExclusive": maximum,
                "colour": colour,
            }
            for key, label, minimum, maximum, colour in AGREEMENT_CLASSES
        ],
        "csv": "country_stats/all_country_statistics.csv",
        "index": "country_stats/country_index.json",
    }
    (country_dir / "metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return metadata


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)
    analysis_root = args.analysis_root.expanduser().resolve()
    country_path = args.countries.expanduser().resolve()
    docs = args.docs.expanduser().resolve()
    if not analysis_root.is_dir():
        raise FileNotFoundError(analysis_root)

    data_dir = docs / "data"
    png_dir = docs / "data_png"
    boundary_dir = docs / "data_boundaries"
    country_dir = docs / "country_stats"
    docs.mkdir(parents=True, exist_ok=True)
    for directory in (data_dir, png_dir, boundary_dir, country_dir):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True, exist_ok=True)

    identity = validate_analysis_identity(analysis_root)
    collection, countries = load_countries(country_path)
    boundary_output = boundary_dir / BOUNDARY_FILENAME
    boundary_output.write_text(
        json.dumps(collection, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8",
    )

    layers = build_layers(analysis_root, data_dir, use_cog=not args.no_cog)
    country_metadata = write_country_outputs(
        analysis_root, countries, country_dir, args.supersample
    )
    catalogue = {
        "schemaVersion": SCHEMA_VERSION,
        "title": "Global KM-GBF strategic action priorities · Target 4 v2",
        "projection": "EPSG:8857",
        "classes": {str(code): ACTION_LABELS[code] for code in ALL_PRIMARY_CODES},
        "colors": {str(code): ACTION_COLORS[code] for code in ALL_PRIMARY_CODES},
        "sspLabels": SSP_LABELS,
        "radiusLabels": {str(radius): label for radius, label in RADIUS_LABELS.items()},
        "agreementClasses": country_metadata["agreementClasses"],
        "countryBoundaries": f"data_boundaries/{BOUNDARY_FILENAME}",
        "countryIndex": country_metadata["index"],
        "countryStatisticsCsv": country_metadata["csv"],
        "countryStatisticsMetadata": "country_stats/metadata.json",
        "interpretation": {
            "selection": country_metadata["selectionInterpretation"],
            "agreement": country_metadata["agreementInterpretation"],
            "calibratedScore": (
                "Fixed positive-only pooled target-specific empirical percentile. "
                "Calibrated scores support member-level action comparison."
            ),
            "target4": (
                "Target 4 combines current extinction-risk-weighted importance, "
                "projected proportional-decline magnitude and taxonomic breadth."
            ),
        },
        **identity,
        "layers": layers,
    }
    (docs / "catalog.json").write_text(
        json.dumps(catalogue, cls=NumpyJSONEncoder, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"WROTE {len(layers)} layers")
    print(f"WROTE {country_metadata['recordCount']} country-group records")
    print(f"CATALOGUE {docs / 'catalog.json'}")


if __name__ == "__main__":
    main()
