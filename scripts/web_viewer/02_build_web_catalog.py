#!/usr/bin/env python3
"""Build the KM-GBF eight-action web catalogue and country statistics.

Eight conservation actions compete.  Target 4 is exported and summarised as a
separate cross-cutting threatened-species conservation layer.  Country results
use exact polygon-intersection areas between the validated EPSG:8857 Natural
Earth 1:10m country geometry and the 50-km Equal Earth raster grid. The outputs
include ensemble-weighted action allocations,
modal areas, agreement, Target 4 diagnostics, and threshold-free continuous
action–Target 4 co-prioritisation.

The script owns ``docs/data``, ``docs/data_png`` and ``docs/country_stats``.  It
never deletes ``docs/index.html``, ``docs/app.js``, ``docs/styles.css`` or the
validated analytical country-boundary GeoJSON. A separate, optionally simplified
1:10m-derived GeoJSON is written for browser display.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import rasterio
from affine import Affine
from rasterio.features import geometry_window
from rasterio.windows import Window
from shapely.geometry import Polygon, mapping, shape
from shapely.prepared import prep

from config import (
    ACTION_COLORS,
    ACTION_LABELS,
    AGREEMENT_CLASSES,
    ALL_PRIMARY_CODES,
    ANALYSIS_ROOT,
    COUNTRY_IDENTIFIER_FIELDS,
    COUNTRY_BOUNDARIES,
    COUNTRY_FIELDS,
    CROSSCUTTING_MANIFEST_NAME,
    DOCS,
    EXPECTED_CALIBRATION_METHOD,
    EXPECTED_CALIBRATION_VERSION,
    EXPECTED_COUNTRY_FEATURES,
    EXPECTED_MEMBER_COUNT,
    CONSERVATION_ACTION_CODES,
    POSTPROCESSING_VERSION,
    RADII,
    RADIUS_LABELS,
    SCHEMA_VERSION,
    DISPLAY_BOUNDARY_FILENAME,
    SSPS,
    SSP_LABELS,
    TARGET4_COLOR,
    TARGET4_DIAGNOSTICS,
    TARGET4_LABEL,
)


@dataclass(frozen=True)
class Country:
    properties: dict
    geometry: object

    @property
    def key(self) -> str:
        return str(self.properties["WEB_ID"])

    @property
    def iso3(self) -> str:
        return str(self.properties["ISO_A3"])

    @property
    def name(self) -> str:
        return str(self.properties.get("ADMIN") or self.properties.get("NAME"))


@dataclass(frozen=True)
class CountryWeights:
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
    def default(self, value):
        if isinstance(value, np.integer):
            return int(value)
        if isinstance(value, np.floating):
            return float(value)
        if isinstance(value, np.ndarray):
            return value.tolist()
        return super().default(value)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument(
        "--countries",
        type=Path,
        default=COUNTRY_BOUNDARIES,
        help="Validated Natural Earth 1:10m Admin-0 GeoJSON in EPSG:8857.",
    )
    parser.add_argument("--docs", type=Path, default=DOCS)
    parser.add_argument(
        "--display-simplify-meters",
        type=float,
        default=2500.0,
        help=(
            "Topology-preserving simplification tolerance for the browser-only "
            "1:10m-derived boundary. Use 0 to retain every source vertex."
        ),
    )
    parser.add_argument(
        "--expected-country-features",
        type=int,
        default=EXPECTED_COUNTRY_FEATURES,
        help="Required feature count in the validated analytical GeoJSON.",
    )
    parser.add_argument(
        "--no-cog",
        action="store_true",
        help="Copy GeoTIFFs rather than converting them to cloud-optimised GeoTIFFs.",
    )
    return parser.parse_args(argv)


def read_json(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return value


def write_json(path: Path, payload: Mapping, *, compact: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    kwargs = {"ensure_ascii": False, "cls": NumpyJSONEncoder}
    if compact:
        kwargs["separators"] = (",", ":")
    else:
        kwargs["indent"] = 2
    temporary.write_text(json.dumps(payload, **kwargs), encoding="utf-8")
    temporary.replace(path)


def validate_analysis_identity(root: Path) -> dict:
    manifest_path = root / CROSSCUTTING_MANIFEST_NAME
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)
    manifest = read_json(manifest_path)
    expected = {
        "postprocessing_version": POSTPROCESSING_VERSION,
        "competing_conservation_action_codes": list(CONSERVATION_ACTION_CODES),
        "target4_crosscutting_code": 4,
        "target4_competes": False,
        "coprioritisation_mode": "continuous_only",
        "expected_member_count": EXPECTED_MEMBER_COUNT,
        "expected_calibration_version": EXPECTED_CALIBRATION_VERSION,
        "expected_calibration_method": EXPECTED_CALIBRATION_METHOD,
    }
    for field, wanted in expected.items():
        if manifest.get(field) != wanted:
            raise ValueError(
                f"{manifest_path}: {field}={manifest.get(field)!r}; expected {wanted!r}"
            )

    counts = {}
    for ssp in SSPS:
        for radius in RADII:
            group = f"{ssp}_rad{radius}"
            metadata_path = root / group / "metadata.json"
            if not metadata_path.is_file():
                raise FileNotFoundError(metadata_path)
            metadata = read_json(metadata_path)
            required = {
                "postprocessing_version": POSTPROCESSING_VERSION,
                "ssp": ssp,
                "radius_pixels": radius,
                "member_count": EXPECTED_MEMBER_COUNT,
                "source_calibration_version": EXPECTED_CALIBRATION_VERSION,
                "source_calibration_method": EXPECTED_CALIBRATION_METHOD,
                "conservation_action_codes": list(CONSERVATION_ACTION_CODES),
                "competing_conservation_action_count": len(CONSERVATION_ACTION_CODES),
                "target4_crosscutting_code": 4,
                "target4_competes": False,
                "all_primary_codes": list(ALL_PRIMARY_CODES),
                "coprioritisation_mode": "continuous_only",
            }
            for field, wanted in required.items():
                if metadata.get(field) != wanted:
                    raise ValueError(
                        f"{metadata_path}: {field}={metadata.get(field)!r}; expected {wanted!r}"
                    )
            counts[group] = int(metadata["member_count"])
    return {
        "ensembleSize": EXPECTED_MEMBER_COUNT,
        "calibrationVersion": EXPECTED_CALIBRATION_VERSION,
        "calibrationMethod": EXPECTED_CALIBRATION_METHOD,
        "postprocessingVersion": POSTPROCESSING_VERSION,
        "coprioritisationMode": "continuous_only",
        "groupMemberCounts": counts,
    }


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stable_country_id(properties: Mapping, index: int, seen: set[str]) -> str:
    candidates = []
    for field in COUNTRY_IDENTIFIER_FIELDS:
        value = str(properties.get(field) or "").strip().upper()
        if value and value != "-99":
            candidates.append(value)
    base = candidates[0] if candidates else f"NE_{index + 1:03d}"
    value = base
    counter = 2
    while value in seen:
        value = f"{base}_{counter}"
        counter += 1
    return value


def load_countries(path: Path, expected_features: int) -> tuple[dict, list[Country]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    collection = read_json(path)
    if collection.get("type") != "FeatureCollection":
        raise ValueError(f"{path}: expected a GeoJSON FeatureCollection")
    if "8857" not in json.dumps(collection.get("crs", {})).upper():
        raise ValueError(f"{path}: country boundaries must declare EPSG:8857")
    features = collection.get("features", [])
    if len(features) != expected_features:
        raise ValueError(
            f"{path}: expected {expected_features} features, found {len(features)}"
        )
    countries: list[Country] = []
    seen: set[str] = set()
    for index, feature in enumerate(features):
        properties = feature.get("properties") or {}
        missing = [name for name in COUNTRY_FIELDS if name not in properties]
        if missing:
            raise ValueError(f"{path}: feature {index} lacks {missing}")
        web_id = stable_country_id(properties, index, seen)
        geometry = shape(feature.get("geometry"))
        if not geometry.is_valid:
            raise ValueError(
                f"{path}: feature {index} ({web_id}) is invalid; use the validated file"
            )
        if geometry.is_empty:
            raise ValueError(f"{path}: feature {index} ({web_id}) has empty geometry")
        retained = {field: properties.get(field) for field in COUNTRY_FIELDS}
        for field in COUNTRY_IDENTIFIER_FIELDS:
            retained[field] = properties.get(field)
        retained["WEB_ID"] = web_id
        countries.append(
            Country(retained, geometry)
        )
        seen.add(web_id)
    countries.sort(key=lambda item: item.name)
    if not countries:
        raise ValueError(f"{path}: no usable country features")
    return collection, countries


def build_display_collection(
    source_collection: Mapping, countries: Sequence[Country], tolerance_m: float
) -> dict:
    if tolerance_m < 0:
        raise ValueError("--display-simplify-meters must be non-negative")
    features = []
    for country in countries:
        geometry = country.geometry
        if tolerance_m > 0:
            simplified = geometry.simplify(tolerance_m, preserve_topology=True)
            if not simplified.is_empty and simplified.is_valid:
                geometry = simplified
        features.append(
            {
                "type": "Feature",
                "properties": country.properties,
                "geometry": mapping(geometry),
            }
        )
    return {
        "type": "FeatureCollection",
        "name": "Natural Earth 1:10m Admin-0 countries (viewer display)",
        "crs": source_collection.get(
            "crs",
            {
                "type": "name",
                "properties": {"name": "urn:ogc:def:crs:EPSG::8857"},
            },
        ),
        "features": features,
    }


def reset_directory(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)


def export_raster(source: Path, destination: Path, use_cog: bool) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.unlink(missing_ok=True)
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
    *,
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


def build_layers(root: Path, data_dir: Path, use_cog: bool) -> list[dict]:
    layers: list[dict] = []
    for ssp in SSPS:
        for radius in RADII:
            folder = root / f"{ssp}_rad{radius}"
            print(f"EXPORT {ssp} rad{radius}")
            add_layer(
                layers,
                folder / "kmgbf_modal_priority.tif",
                f"priority_{ssp}_rad{radius}.tif",
                "Modal conservation action (eight-action competition)",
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
                "Modal conservation-action ensemble agreement",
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
                folder / "kmgbf_mean_winning_margin_eight_actions_calibrated.tif",
                f"winning_margin_{ssp}_rad{radius}.tif",
                "Mean eight-action calibrated winning margin",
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

            for code in CONSERVATION_ACTION_CODES:
                label = ACTION_LABELS[code]
                add_layer(
                    layers,
                    folder / f"policy_selection_percent_code{code}.tif",
                    f"selection_code{code}_{ssp}_rad{radius}.tif",
                    f"{label} · ensemble-weighted selection",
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
                    folder / f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif",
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

            add_layer(
                layers,
                folder / "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif",
                f"target4_crosscutting_{ssp}_rad{radius}.tif",
                f"{TARGET4_LABEL} · mean calibrated score",
                "continuous",
                "target4",
                ssp,
                radius,
                data_dir,
                use_cog,
                min=0,
                max=100,
                units="empirical percentile",
                palette="t4",
                metric="target4_crosscutting_score",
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
                    min=0,
                    max=100,
                    units="ensemble mean, 0–100",
                    palette=definition["palette"],
                    metric=metric,
                )

            for code in CONSERVATION_ACTION_CODES:
                label = ACTION_LABELS[code]
                coprior_layers = (
                    (
                        f"coprioritisation_mean_t4_score_when_action_code{code}.tif",
                        f"coprior_mean_t4_action_code{code}_{ssp}_rad{radius}.tif",
                        f"Spatial association · mean calibrated T4 score within observations selecting {label}",
                        "coprioritisation_mean_t4_within_action",
                        "calibrated percentile",
                        "t4",
                    ),
                    (
                        f"coprioritisation_t4_signal_allocation_percent_code{code}.tif",
                        f"coprior_t4_signal_allocation_code{code}_{ssp}_rad{radius}.tif",
                        f"Spatial allocation · share of total modelled T4 priority signal associated with {label}",
                        "coprioritisation_t4_signal_allocation",
                        "% of total calibrated Target 4 signal",
                        "action_t4_signal",
                    ),
                )
                for filename, output, title, metric, units, palette in coprior_layers:
                    add_layer(
                        layers,
                        folder / filename,
                        output,
                        title,
                        "continuous",
                        "coprioritisation",
                        ssp,
                        radius,
                        data_dir,
                        use_cog,
                        action=code,
                        min=0,
                        max=100,
                        units=units,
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
        raise ValueError(f"Unsupported geometry type: {geometry.geom_type}")


def cell_polygon(transform: Affine, row: int, col: int) -> Polygon:
    """Return the exact projected polygon of one raster cell."""
    return Polygon(
        [
            transform * (col, row),
            transform * (col + 1, row),
            transform * (col + 1, row + 1),
            transform * (col, row + 1),
        ]
    )


def exact_country_weights(
    dataset: rasterio.io.DatasetReader, country: Country
) -> CountryWeights:
    """Calculate exact cell-country intersection fractions in EPSG:8857.

    Components are windowed independently so geographically dispersed countries
    do not trigger world-sized candidate windows. Interior cells use their full
    polygon area; boundary cells use Shapely polygon intersections. No raster
    supersampling or centre-point approximation is used.
    """
    accumulated: dict[tuple[int, int], float] = defaultdict(float)
    full_window = Window(0, 0, dataset.width, dataset.height)
    for component in component_geometries(country.geometry):
        prepared = prep(component)
        try:
            window = geometry_window(dataset, [mapping(component)], pad_x=0, pad_y=0)
            window = window.intersection(full_window)
        except Exception:
            continue
        row0 = max(0, int(math.floor(window.row_off)))
        col0 = max(0, int(math.floor(window.col_off)))
        row1 = min(dataset.height, int(math.ceil(window.row_off + window.height)))
        col1 = min(dataset.width, int(math.ceil(window.col_off + window.width)))
        height, width = row1 - row0, col1 - col0
        if height <= 0 or width <= 0:
            continue
        for row in range(row0, row1):
            for col in range(col0, col1):
                cell = cell_polygon(dataset.transform, row, col)
                if not prepared.intersects(cell):
                    continue
                cell_area = float(cell.area)
                if cell_area <= 0:
                    raise ValueError("Raster cell has non-positive projected area")
                if prepared.covers(cell):
                    intersection_area = cell_area
                else:
                    intersection_area = float(component.intersection(cell).area)
                if intersection_area <= 0:
                    continue
                key = row, col
                accumulated[key] = min(
                    1.0,
                    accumulated[key] + min(1.0, intersection_area / cell_area),
                )
    if not accumulated:
        return CountryWeights(
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.float64),
        )
    keys = sorted(accumulated)
    return CountryWeights(
        np.asarray([key[0] for key in keys], dtype=np.int32),
        np.asarray([key[1] for key in keys], dtype=np.int32),
        np.asarray([accumulated[key] for key in keys], dtype=np.float64),
    )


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
            raise ValueError(f"{path}: grid differs from the reference")
        band = source.read(1, masked=True)
    return np.asarray(band.astype("float32").filled(np.nan), dtype=np.float32)


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float | None:
    valid = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not np.any(valid):
        return None
    return float(np.average(values[valid], weights=weights[valid]))


def weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float | None:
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
    return float(np.interp(q, cumulative, values))


def rounded(value: float | None, digits: int = 4) -> float | None:
    if value is None or not np.isfinite(value):
        return None
    result = round(float(value), digits)
    # JSON permits -0.0, but it is visually misleading in percentage displays.
    return 0.0 if result == 0 else result


def ratio_percent(numerator: float | None, denominator: float | None) -> float | None:
    if numerator is None or denominator is None or denominator <= 0:
        return None
    return 100.0 * numerator / denominator


def load_group_arrays(folder: Path, grid: GridDefinition) -> dict[str, np.ndarray]:
    paths: dict[str, Path] = {
        "modal_priority": folder / "kmgbf_modal_priority.tif",
        "modal_agreement": folder / "kmgbf_modal_priority_agreement_percent.tif",
        "available_member_count": folder / "available_member_count.tif",
        "target4_calibrated_score": folder / "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif",
        "target4_valid_member_count": folder / "target4_crosscutting_valid_member_count.tif",
    }
    for code in ALL_PRIMARY_CODES:
        paths[f"selection_{code}"] = folder / f"policy_selection_percent_code{code}.tif"
    for code in CONSERVATION_ACTION_CODES:
        paths[f"calibrated_score_{code}"] = folder / f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif"
        paths[f"coprior_mean_t4_action_{code}"] = folder / f"coprioritisation_mean_t4_score_when_action_code{code}.tif"
        paths[f"coprior_t4_signal_allocation_{code}"] = folder / f"coprioritisation_t4_signal_allocation_percent_code{code}.tif"
    for metric, definition in TARGET4_DIAGNOSTICS.items():
        paths[metric] = folder / definition["file"]
    return {name: read_array(path, grid) for name, path in paths.items()}


def empty_country_record(country: Country, ssp: str, radius: int) -> dict:
    record = {
        field: country.properties.get(field)
        for field in ["WEB_ID", "ADM0_A3", *COUNTRY_FIELDS]
    }
    record.update(
        {
            "ssp": ssp,
            "ssp_label": SSP_LABELS[ssp],
            "radius": radius,
            "radius_label": RADIUS_LABELS[radius],
            "valid_analysed_area_km2": 0.0,
            "valid_analysed_cells": 0,
            "valid_analysed_equivalent_cells": 0.0,
            "modal_portfolio": [],
            "ensemble_weighted_allocations": {},
            "action_metrics": {},
            "modal_agreement": {},
            "target4": {},
            "coprioritisation": {},
            "comparison_metrics": {},
        }
    )
    return record


def summarise_country(
    country: Country,
    weights: CountryWeights,
    arrays: Mapping[str, np.ndarray],
    ssp: str,
    radius: int,
    cell_area_km2: float,
) -> dict:
    if weights.fractions.size == 0:
        return empty_country_record(country, ssp, radius)
    record = {
        field: country.properties.get(field)
        for field in ["WEB_ID", "ADM0_A3", *COUNTRY_FIELDS]
    }
    record.update(
        {
            "ssp": ssp,
            "ssp_label": SSP_LABELS[ssp],
            "radius": radius,
            "radius_label": RADIUS_LABELS[radius],
        }
    )
    rr, cc = weights.rows, weights.cols
    fractions = weights.fractions.astype(np.float64)
    available = arrays["available_member_count"][rr, cc]
    analysed = np.isfinite(available) & (available > 0) & (fractions > 0)
    area_weights = np.where(analysed, fractions, 0.0)
    equivalent_cells = float(np.sum(area_weights))
    record["valid_analysed_area_km2"] = rounded(equivalent_cells * cell_area_km2, 2)
    record["valid_analysed_cells"] = int(np.count_nonzero(analysed))
    record["valid_analysed_equivalent_cells"] = rounded(equivalent_cells, 3)

    modal = arrays["modal_priority"][rr, cc]
    modal_denominator = float(np.sum(area_weights[np.isfinite(modal)]))
    modal_shares: dict[int, float] = {}
    modal_portfolio = []
    for code in ALL_PRIMARY_CODES:
        equivalent = float(np.sum(area_weights[np.isclose(modal, code, rtol=0.0, atol=1.0e-6)]))
        share = 100.0 * equivalent / modal_denominator if modal_denominator > 0 else 0.0
        modal_shares[code] = share
        modal_portfolio.append(
            {
                "code": code,
                "label": ACTION_LABELS[code],
                "area_km2": rounded(equivalent * cell_area_km2, 2),
                "area_percent": rounded(share, 4),
            }
        )
    modal_portfolio.sort(key=lambda item: (-item["area_percent"], item["code"]))
    record["modal_portfolio"] = modal_portfolio
    # Backward-compatible alias for the older front end.
    record["portfolio"] = modal_portfolio
    record["code0_modal_area_percent"] = rounded(modal_shares[0], 4)
    record["tie_modal_area_percent"] = rounded(modal_shares[97], 4)

    agreement = arrays["modal_agreement"][rr, cc]
    agreement_weights = np.where(analysed & np.isfinite(agreement), fractions, 0.0)
    class_summaries = []
    class_total = float(np.sum(agreement_weights))
    for key, label, minimum, maximum, colour in AGREEMENT_CLASSES:
        in_class = np.isfinite(agreement) & (agreement >= minimum) & (agreement < maximum)
        value = float(np.sum(agreement_weights[in_class]))
        class_summaries.append(
            {
                "key": key,
                "label": label,
                "colour": colour,
                "area_percent": rounded(100.0 * value / class_total if class_total else 0.0, 4),
            }
        )
    dominant = max(class_summaries, key=lambda item: item["area_percent"])
    record["modal_agreement"] = {
        "mean_percent": rounded(weighted_mean(agreement, agreement_weights), 4),
        "p25_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.25), 4),
        "median_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.50), 4),
        "p75_percent": rounded(weighted_quantile(agreement, agreement_weights, 0.75), 4),
        "dominant_class": dominant["key"] if class_total else None,
        "classes": class_summaries,
    }

    allocations: dict[str, dict] = {}
    for code in ALL_PRIMARY_CODES:
        allocation = weighted_mean(arrays[f"selection_{code}"][rr, cc], area_weights)
        allocations[str(code)] = {
            "code": code,
            "label": ACTION_LABELS[code],
            "area_percent": rounded(allocation, 4),
            "expected_area_km2": rounded(
                equivalent_cells * cell_area_km2 * allocation / 100.0
                if allocation is not None
                else None,
                2,
            ),
        }
    record["ensemble_weighted_allocations"] = allocations
    allocation_sum = sum(
        item["area_percent"] for item in allocations.values() if item["area_percent"] is not None
    )
    record["ensemble_weighted_allocation_sum_percent"] = rounded(allocation_sum, 4)

    action_metrics: dict[str, dict] = {}
    for code in CONSERVATION_ACTION_CODES:
        allocation = allocations[str(code)]["area_percent"]
        score = weighted_mean(arrays[f"calibrated_score_{code}"][rr, cc], area_weights)
        action_metrics[str(code)] = {
            "code": code,
            "label": ACTION_LABELS[code],
            "modal_area_percent": rounded(modal_shares[code], 4),
            "ensemble_weighted_allocation_percent": allocation,
            "mean_selection_percent": allocation,
            "mean_calibrated_score": rounded(score, 4),
            "expected_allocated_area_km2": allocations[str(code)]["expected_area_km2"],
        }
    record["action_metrics"] = action_metrics
    if equivalent_cells > 0:
        modal_leader = max(CONSERVATION_ACTION_CODES, key=lambda code: modal_shares[code])
        allocation_leader = max(
            CONSERVATION_ACTION_CODES,
            key=lambda code: action_metrics[str(code)]["ensemble_weighted_allocation_percent"]
            if action_metrics[str(code)]["ensemble_weighted_allocation_percent"] is not None
            else -1,
        )
    else:
        modal_leader = allocation_leader = None
    record["leading_action_code"] = modal_leader
    record["leading_action_label"] = ACTION_LABELS[modal_leader] if modal_leader is not None else None
    record["leading_action_modal_area_percent"] = (
        rounded(modal_shares[modal_leader], 4) if modal_leader is not None else None
    )
    record["leading_selection_action_code"] = allocation_leader
    record["leading_selection_action_label"] = (
        ACTION_LABELS[allocation_leader] if allocation_leader is not None else None
    )

    target4_score = arrays["target4_calibrated_score"][rr, cc]
    t4 = {
        "label": TARGET4_LABEL,
        "competes_with_actions": False,
        "co_prioritisation_mode": "continuous_only",
        "mean_calibrated_score": rounded(weighted_mean(target4_score, area_weights), 4),
        "p25_calibrated_score": rounded(weighted_quantile(target4_score, area_weights, 0.25), 4),
        "median_calibrated_score": rounded(weighted_quantile(target4_score, area_weights, 0.50), 4),
        "p75_calibrated_score": rounded(weighted_quantile(target4_score, area_weights, 0.75), 4),
    }
    for metric in TARGET4_DIAGNOSTICS:
        t4[metric] = rounded(weighted_mean(arrays[metric][rr, cc], area_weights), 4)
    record["target4"] = t4

    # Reconstruct country-level continuous T4 signal accounting.  The per-cell
    # allocation map is a ratio; the Target 4 mean and valid-member count recover
    # its denominator so national shares are ratios of weighted signal totals,
    # not unweighted averages of cell-level percentages.
    t4_valid_count = arrays["target4_valid_member_count"][rr, cc]
    total_t4_signal_cell = np.where(
        np.isfinite(target4_score) & np.isfinite(t4_valid_count),
        np.clip(target4_score, 0, None) * np.clip(t4_valid_count, 0, None),
        0.0,
    )
    country_total_t4_signal = float(np.sum(area_weights * total_t4_signal_cell))
    coprioritisation: dict[str, dict] = {}
    allocated_t4_signal = 0.0
    for code in CONSERVATION_ACTION_CODES:
        allocation_map = arrays[f"coprior_t4_signal_allocation_{code}"][rr, cc]
        action_t4_signal_cell = total_t4_signal_cell * np.where(
            np.isfinite(allocation_map), np.clip(allocation_map, 0, 100) / 100.0, 0.0
        )
        country_action_t4_signal = float(np.sum(area_weights * action_t4_signal_cell))
        allocated_t4_signal += country_action_t4_signal
        mean_map = arrays[f"coprior_mean_t4_action_{code}"][rr, cc]
        selected_t4_count_cell = np.divide(
            action_t4_signal_cell,
            mean_map,
            out=np.zeros_like(action_t4_signal_cell, dtype=np.float64),
            where=np.isfinite(mean_map) & (mean_map > 0),
        )
        country_selected_t4_count = float(np.sum(area_weights * selected_t4_count_cell))
        mean_t4 = (
            country_action_t4_signal / country_selected_t4_count
            if country_selected_t4_count > 0
            else None
        )
        signal_allocation = (
            100.0 * country_action_t4_signal / country_total_t4_signal
            if country_total_t4_signal > 0
            else None
        )
        coprioritisation[str(code)] = {
            "code": code,
            "label": ACTION_LABELS[code],
            "mean_target4_score_within_selected_action": rounded(mean_t4, 4),
            "target4_weighted_action_allocation_percent": rounded(signal_allocation, 4),
            "mean_score_denominator": (
                "Exact-area-weighted eligible member-cell observations selecting "
                "this action as the unique winner."
            ),
            "allocation_denominator": (
                "Total exact-area-weighted modelled T4 priority signal across all "
                "T4-valid member-cell observations in the country."
            ),
            "interpretation": "spatial_association_and_allocation_not_causal_effectiveness",
        }
    record["coprioritisation"] = coprioritisation
    record["target4_signal_allocated_to_actions_percent"] = rounded(
        ratio_percent(allocated_t4_signal, country_total_t4_signal), 4
    )
    record["target4_signal_unassigned_percent"] = rounded(
        max(0.0, 100.0 - record["target4_signal_allocated_to_actions_percent"])
        if record["target4_signal_allocated_to_actions_percent"] is not None
        else None,
        4,
    )
    record["target4_signal_unassigned_definition"] = (
        "Modelled T4 priority signal with code 0, code 97, or no valid action "
        "selection; retained in the total-signal denominator but not allocated "
        "to any of the eight actions."
    )

    valid_share_items = [
        item
        for item in coprioritisation.values()
        if item["target4_weighted_action_allocation_percent"] is not None
    ]
    valid_intensity_items = [
        item
        for item in coprioritisation.values()
        if item["mean_target4_score_within_selected_action"] is not None
    ]
    top_share = max(
        valid_share_items,
        key=lambda item: item["target4_weighted_action_allocation_percent"],
        default=None,
    )
    top_intensity = max(
        valid_intensity_items,
        key=lambda item: item["mean_target4_score_within_selected_action"],
        default=None,
    )
    # These precomputed values make the scenario-by-radius table auditable: every
    # cell comes from one country/SSP/radius record, never from a pooled average.
    record["comparison_metrics"] = {
        "largest_t4_priority_share_action_code": top_share["code"] if top_share else None,
        "largest_t4_priority_share_action_label": top_share["label"] if top_share else None,
        "largest_t4_priority_share_percent": (
            top_share["target4_weighted_action_allocation_percent"] if top_share else None
        ),
        "highest_mean_t4_priority_action_code": top_intensity["code"] if top_intensity else None,
        "highest_mean_t4_priority_action_label": top_intensity["label"] if top_intensity else None,
        "highest_mean_t4_priority_score": (
            top_intensity["mean_target4_score_within_selected_action"]
            if top_intensity
            else None
        ),
    }
    return record


def write_country_outputs(
    root: Path,
    countries: list[Country],
    country_dir: Path,
    analytical_boundary: Path,
    display_simplify_meters: float,
) -> dict:
    reference_path = root / f"{SSPS[0]}_rad{RADII[0]}" / "kmgbf_modal_priority.tif"
    grid = grid_definition(reference_path)
    with rasterio.open(reference_path) as reference:
        weights = {
            country.key: exact_country_weights(reference, country)
            for country in countries
        }
    determinant = abs(grid.transform.a * grid.transform.e - grid.transform.b * grid.transform.d)
    cell_area_km2 = determinant / 1_000_000.0
    records_by_iso: dict[str, list[dict]] = {country.key: [] for country in countries}
    all_records: list[dict] = []
    for ssp in SSPS:
        for radius in RADII:
            print(f"SUMMARISE COUNTRIES {ssp} rad{radius}")
            arrays = load_group_arrays(root / f"{ssp}_rad{radius}", grid)
            for country in countries:
                record = summarise_country(
                    country,
                    weights[country.key],
                    arrays,
                    ssp,
                    radius,
                    cell_area_km2,
                )
                records_by_iso[country.key].append(record)
                all_records.append(record)
            arrays.clear()

    by_iso = country_dir / "by_iso"
    by_iso.mkdir(parents=True, exist_ok=True)
    for country in countries:
        write_json(
            by_iso / f"{country.key}.json",
            {
                "schemaVersion": SCHEMA_VERSION,
                "country": country.properties,
                "records": records_by_iso[country.key],
            },
            compact=True,
        )
    index = [
        {
            **country.properties,
            "stats": f"country_stats/by_iso/{country.key}.json",
            "record_count": len(records_by_iso[country.key]),
        }
        for country in countries
    ]
    write_json(
        country_dir / "country_index.json",
        {
            "schemaVersion": SCHEMA_VERSION,
            "countries": index,
            "defaultCountry": "KEN" if "KEN" in records_by_iso else countries[0].key,
        },
    )

    fieldnames = ["WEB_ID", "ADM0_A3", *COUNTRY_FIELDS] + [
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
        "ensemble_weighted_allocation_sum_percent",
        "modal_agreement_mean_percent",
        "modal_agreement_median_percent",
        "code0_modal_area_percent",
        "tie_modal_area_percent",
        "code0_ensemble_weighted_allocation_percent",
        "tie_ensemble_weighted_allocation_percent",
        "target4_mean_calibrated_score",
        "target4_median_calibrated_score",
        "target4_signal_allocated_to_actions_percent",
        "target4_signal_unassigned_percent",
        "largest_t4_priority_share_action_code",
        "largest_t4_priority_share_action_label",
        "largest_t4_priority_share_percent",
        "highest_mean_t4_priority_action_code",
        "highest_mean_t4_priority_action_label",
        "highest_mean_t4_priority_score",
    ]
    for code in CONSERVATION_ACTION_CODES:
        fieldnames.extend(
            [
                f"code{code}_modal_area_percent",
                f"code{code}_ensemble_weighted_allocation_percent",
                f"code{code}_expected_allocated_area_km2",
                f"code{code}_mean_calibrated_score",
                f"code{code}_mean_t4_score_within_selected_action",
                f"code{code}_t4_weighted_action_allocation_percent",
            ]
        )
    fieldnames.extend(TARGET4_DIAGNOSTICS)
    for key, *_ in AGREEMENT_CLASSES:
        fieldnames.append(f"agreement_class_{key}_area_percent")

    with (country_dir / "all_country_statistics.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in all_records:
            flat = {
                field: record.get(field)
                for field in ["WEB_ID", "ADM0_A3", *COUNTRY_FIELDS]
            }
            for field in fieldnames:
                if field in record and not isinstance(record[field], (dict, list)):
                    flat[field] = record[field]
            agreement = record.get("modal_agreement", {})
            flat["modal_agreement_mean_percent"] = agreement.get("mean_percent")
            flat["modal_agreement_median_percent"] = agreement.get("median_percent")
            allocations = record.get("ensemble_weighted_allocations", {})
            flat["code0_ensemble_weighted_allocation_percent"] = allocations.get("0", {}).get("area_percent")
            flat["tie_ensemble_weighted_allocation_percent"] = allocations.get("97", {}).get("area_percent")
            for code in CONSERVATION_ACTION_CODES:
                metrics = record.get("action_metrics", {}).get(str(code), {})
                coprior = record.get("coprioritisation", {}).get(str(code), {})
                flat[f"code{code}_modal_area_percent"] = metrics.get("modal_area_percent")
                flat[f"code{code}_ensemble_weighted_allocation_percent"] = metrics.get("ensemble_weighted_allocation_percent")
                flat[f"code{code}_expected_allocated_area_km2"] = metrics.get("expected_allocated_area_km2")
                flat[f"code{code}_mean_calibrated_score"] = metrics.get("mean_calibrated_score")
                flat[f"code{code}_mean_t4_score_within_selected_action"] = coprior.get("mean_target4_score_within_selected_action")
                flat[f"code{code}_t4_weighted_action_allocation_percent"] = coprior.get("target4_weighted_action_allocation_percent")
            t4 = record.get("target4", {})
            flat["target4_mean_calibrated_score"] = t4.get("mean_calibrated_score")
            flat["target4_median_calibrated_score"] = t4.get("median_calibrated_score")
            flat["target4_signal_allocated_to_actions_percent"] = record.get("target4_signal_allocated_to_actions_percent")
            flat["target4_signal_unassigned_percent"] = record.get("target4_signal_unassigned_percent")
            comparison = record.get("comparison_metrics", {})
            for field in (
                "largest_t4_priority_share_action_code",
                "largest_t4_priority_share_action_label",
                "largest_t4_priority_share_percent",
                "highest_mean_t4_priority_action_code",
                "highest_mean_t4_priority_action_label",
                "highest_mean_t4_priority_score",
            ):
                flat[field] = comparison.get(field)
            for metric in TARGET4_DIAGNOSTICS:
                flat[metric] = t4.get(metric)
            for item in agreement.get("classes", []):
                flat[f"agreement_class_{item['key']}_area_percent"] = item["area_percent"]
            writer.writerow(flat)

    metadata = {
        "schemaVersion": SCHEMA_VERSION,
        "recordCount": len(all_records),
        "countryCount": len(countries),
        "groupsPerCountry": len(SSPS) * len(RADII),
        "projection": "EPSG:8857 Equal Earth",
        "cellAreaKm2": cell_area_km2,
        "analyticalBoundary": analytical_boundary.name,
        "analyticalBoundarySha256": file_sha256(analytical_boundary),
        "analyticalBoundaryFeatureCount": len(countries),
        "analyticalBoundaryScale": "Natural Earth 1:10m Admin-0 Countries",
        "displayBoundary": DISPLAY_BOUNDARY_FILENAME,
        "displaySimplificationMeters": display_simplify_meters,
        "coPrioritisationMode": "continuous_only",
        "areaWeighting": (
            "Exact Equal Earth polygon-intersection area between each 50-km grid "
            "cell and the validated Natural Earth 1:10m country geometry; no "
            "supersampling or centre-point approximation."
        ),
        "modalAreaInterpretation": (
            "Fraction of analysed national area assigned to each modal eight-action class."
        ),
        "ensembleWeightedAllocationInterpretation": (
            "Country-area-weighted mean of cell-level member-selection percentages. "
            "It represents expected allocated area across equally weighted ensemble members."
        ),
        "agreementInterpretation": (
            "Percentage of available ensemble members supporting the modal conservation action; "
            "an ensemble summary, not a probability."
        ),
        "target4Interpretation": (
            "Cross-cutting threatened-species conservation importance; Target 4 does not "
            "compete in the eight-action winner selection."
        ),
        "coprioritisationInterpretation": (
            "Continuous co-prioritisation reports two spatial summaries, not causal "
            "effectiveness or realised species recovery. First, mean calibrated Target 4 "
            "intensity is the area-weighted modelled T4 signal divided by the area-weighted "
            "eligible member-cell observations selecting an action as unique winner. Second, "
            "T4 national coverage is the action-associated modelled T4 signal divided by "
            "total modelled T4 signal across all T4-valid member-cell observations in the "
            "country. Signal associated with code 0, code 97, or no valid action selection "
            "remains unallocated, so the eight action shares can sum to less than 100 percent. "
            "It is not physical land coverage or conservation effectiveness. No Target 4 "
            "threshold is used."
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
    write_json(country_dir / "metadata.json", metadata)
    return metadata


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)
    root = args.analysis_root.expanduser().resolve()
    countries_path = args.countries.expanduser().resolve()
    docs = args.docs.expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(root)
    # Read the GeoJSON before touching output directories.  This also makes the
    # safe same-path case work when the canonical boundary already lives in docs.
    collection, countries = load_countries(
        countries_path, args.expected_country_features
    )
    display_collection = build_display_collection(
        collection, countries, args.display_simplify_meters
    )
    identity = validate_analysis_identity(root)

    docs.mkdir(parents=True, exist_ok=True)
    data_dir = docs / "data"
    png_dir = docs / "data_png"
    country_dir = docs / "country_stats"
    boundary_dir = docs / "data_boundaries"
    reset_directory(data_dir)
    reset_directory(png_dir)
    reset_directory(country_dir)
    boundary_dir.mkdir(parents=True, exist_ok=True)
    # The validated analytical input may itself live in this directory. Never
    # delete, rewrite, or rename it. Only the distinct browser-display derivative
    # is generated here.
    display_boundary_path = boundary_dir / DISPLAY_BOUNDARY_FILENAME
    if display_boundary_path.resolve() == countries_path:
        raise ValueError("Display boundary path must differ from analytical input")
    write_json(display_boundary_path, display_collection, compact=True)

    layers = build_layers(root, data_dir, not args.no_cog)
    country_metadata = write_country_outputs(
        root,
        countries,
        country_dir,
        countries_path,
        args.display_simplify_meters,
    )
    catalogue = {
        "schemaVersion": SCHEMA_VERSION,
        "title": "Global KM-GBF conservation priorities with cross-cutting Target 4",
        "projection": "EPSG:8857",
        "framework": "eight_conservation_actions_plus_cross_cutting_target4",
        "conservationtActionCodes": list(CONSERVATION_ACTION_CODES),
        "classes": {str(code): ACTION_LABELS[code] for code in ALL_PRIMARY_CODES},
        "colors": {str(code): ACTION_COLORS[code] for code in ALL_PRIMARY_CODES},
        "target4CrossCutting": {
            "code": 4,
            "label": TARGET4_LABEL,
            "color": TARGET4_COLOR,
            "competes": False,
            "coPrioritisationMode": "continuous_only",
        },
        "sspLabels": SSP_LABELS,
        "radiusLabels": {str(radius): label for radius, label in RADIUS_LABELS.items()},
        "agreementClasses": country_metadata["agreementClasses"],
        "countryBoundaries": f"data_boundaries/{DISPLAY_BOUNDARY_FILENAME}",
        "countryBoundarySource": {
            "file": countries_path.name,
            "scale": "Natural Earth 1:10m Admin-0 Countries",
            "featureCount": len(countries),
            "sha256": country_metadata["analyticalBoundarySha256"],
            "areaMethod": "exact_cell_country_polygon_intersection",
            "displaySimplificationMeters": args.display_simplify_meters,
        },
        "countryIndex": country_metadata["index"],
        "countryStatisticsCsv": country_metadata["csv"],
        "countryStatisticsMetadata": "country_stats/metadata.json",
        "interpretation": {
            "modalArea": country_metadata["modalAreaInterpretation"],
            "ensembleWeightedAllocation": country_metadata[
                "ensembleWeightedAllocationInterpretation"
            ],
            "agreement": country_metadata["agreementInterpretation"],
            "calibratedScore": (
                "Frozen positive-only pooled target-specific empirical percentile."
            ),
            "target4": country_metadata["target4Interpretation"],
            "coprioritisation": country_metadata["coprioritisationInterpretation"],
        },
        **identity,
        "layers": layers,
    }
    write_json(docs / "catalog.json", catalogue)
    print(f"WROTE {len(layers)} layers")
    print(f"WROTE {country_metadata['recordCount']} country-group records")
    print(f"CATALOGUE {docs / 'catalog.json'}")
    print("PRESERVED front-end files and country boundary directory")


if __name__ == "__main__":
    main()
